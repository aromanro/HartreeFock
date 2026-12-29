#include "TDHFDavidson.h"
#include "ElectronicSolverPolicy.h"
#include "CI.h"
#include "CISolver.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>

namespace HartreeFock::TDHF {
    using Eigen::Index;
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    using CIS = RestrictedConfigurationIInteractionSingles;

    Index subspaceCapacity(Index n, Index skipped, Index k)
    {
        if (n <= 0 || n > (std::numeric_limits<int>::max)() || skipped < 0 || skipped >= n ||
            k <= 0 || k > n-skipped)
            throw std::invalid_argument("Invalid TDHF Davidson dimensions");
        const Index active = n-skipped;
        const auto budget = CIWorkspaceLimit({});
        // Three full-length basis blocks, solutions, corrections,
        // deflation vectors, restart scratch and projected eigensystems.
        auto fits = [&](Index m) {
            const double elements = double(n)*(3.*m+16.*k+skipped+24.) + 28.*m*m;
            return elements*sizeof(double) <= budget;
        };
        const Index preferred = static_cast<Index>((std::min<long long>)(active, (std::max)(48LL,6LL*k+16)));
        if (fits(preferred)) return preferred;
        // After a restart keep both amplitudes per mode, the two stability
        // guards and enough room for a complete block of their corrections.
        const Index compact = static_cast<Index>((std::min<long long>)(active,4LL*k+4));
        if (fits(compact)) return compact;
        throw std::length_error("TDHF Davidson workspace exceeded. Reduce roots or basis size.");
    }

    namespace {
        void check(const Operator& h)
        {
            if (h.cancel) throw std::runtime_error("TDHF calculation cancelled");
        }

        // Compute both images of each new block in one pass over the upper
        // triangle. The UHF zero-mode search initially needs just A.
        void products(const Operator& h, const Eigen::Ref<const MatrixXd>& v,
            Eigen::Ref<MatrixXd> av, Eigen::Ref<MatrixXd> bv)
        {
            av.setZero();
            bv.setZero();
            for (Index i = 0; i < h.size; ++i) {
                check(h);
                for (Index j = i; j < h.size; ++j) {
                    const double a = h.a(i,j);
                    av.row(i) += a*v.row(j);
                    if (i != j) av.row(j) += a*v.row(i);
                    if (bv.cols()) {
                        const double b = h.b(i,j);
                        bv.row(i) += b*v.row(j);
                        if (i != j) bv.row(j) += b*v.row(i);
                    }
                }
            }
            check(h); // The last product can also finish the all-dark UTDHF search.
            if (!av.allFinite() || !bv.allFinite())
                throw std::runtime_error("Non-finite TDHF product");
        }

        MatrixXd zeroModes(const Operator& h, const VectorXd& diag, const MatrixXd& ov)
        {
            if (ov.rows() != h.size || ov.cols() != 3 || !ov.allFinite())
                throw std::invalid_argument("Invalid UTDHF position integrals");
            auto apply = [&](const VectorXd& x) {
                MatrixXd y(h.size,1), empty(h.size,0);
                products(h,x,y,empty);
                return VectorXd(y.col(0));
            };
            const int n = static_cast<int>(h.size);
            constexpr double tol = darkEnergyTolerance;
            // A common nullspace of A and B is harmless only when it is
            // dipole-inactive. Match the dense test before deflating it.
            for (int k = (std::min)(2,n);;) {
                const auto low = CI::davidson(apply, diag, k, tol * .01, CIWorkspaceLimit({}));
                if (low.energies[0] < -tol)
                    throw std::runtime_error("UTDHF reference has a negative A eigenvalue");
                const Index skipped = (low.energies.array() <= tol).count();
                if (!skipped) return MatrixXd(n,0);
                if (skipped == k && k < n) {
                    k += (std::min)(k, n-k);
                    continue;
                }
                MatrixXd z = low.vectors.leftCols(skipped), az(n,skipped), bz(n,skipped);
                products(h,z,az,bz);
                if (!(az.colwise().norm().maxCoeff() <= tol && bz.norm() <= tol &&
                    (ov.transpose()*z).norm() <= darkPositionTolerance))
                    throw std::runtime_error("UTDHF zero modes are coupled or dipole-active");
                return z;
            }
        }

        MatrixXd projected(const MatrixXd& a)
        {
            if (!a.allFinite() || (a-a.transpose()).norm() > 1.e-10*(std::max)(1.,a.norm()))
                throw std::runtime_error("Invalid projected TDHF block");
            return .5*(a+a.transpose());
        }

        double divide(double x, double gap)
        {
            return x/(std::abs(gap) < 1.e-6 ? std::copysign(1.e-6,gap) : gap);
        }

        CIS::TDHFModes solve(const Operator& h, const MatrixXd& z,
            const VectorXd& da, const VectorXd& db, Index k)
        {
            const Index n = h.size, active = n-z.cols();
            const Index capacity = subspaceCapacity(n,z.cols(),k);
            MatrixXd basis(n,capacity), aBasis(n,capacity), bBasis(n,capacity);
            Index dim = 0, computed = 0;
            auto append = [&](VectorXd x) {
                if (dim == capacity) return;
                const double norm = x.norm();
                if (!std::isfinite(norm)) throw std::runtime_error("Invalid TDHF search direction");
                if (!norm) return;
                x /= norm;
                for (int pass = 0; pass < 2; ++pass) {
                    for (Index i = 0; i < z.cols(); ++i) x -= z.col(i).dot(x)*z.col(i);
                    for (Index i = 0; i < dim; ++i) x -= basis.col(i).dot(x)*basis.col(i);
                }
                const double length = x.norm();
                if (length > 1.e-10) basis.col(dim++) = x/length;
            };

            std::vector<Index> order(static_cast<std::size_t>(n));
            std::iota(order.begin(), order.end(), Index(0));
            const Index seeds = (std::min)(capacity,k+6);
            // A large A_ii can still have the lowest frequency when B_ii
            // nearly cancels it. In a diagonal problem the preconditioned
            // residual can lie entirely inside V, so ordering by A alone can
            // converge to a higher exact eigenpair and miss the soft mode.
            VectorXd estimate(n);
            for (Index i = 0; i < n; ++i) {
                const double minus = da[i]-db[i], plus = da[i]+db[i];
                if (!z.cols() && (minus <= 1.e-12 || plus <= 0.))
                    throw std::runtime_error("Unstable TDHF stability diagonal");
                estimate[i] = minus*plus;
            }
            if (!estimate.allFinite()) throw std::runtime_error("Invalid TDHF frequency estimate");
            std::partial_sort(order.begin(),order.begin()+seeds,order.end(),
                [&](Index i, Index j) { return estimate[i] < estimate[j]; });
            // Include components outside the lowest diagonal's symmetry sector.
            std::minstd_rand random(139);
            for (Index j = 0; j < seeds; ++j) {
                VectorXd x = VectorXd::Unit(n,order[j]);
                for (Index i = 0; i < n; ++i)
                    x[i] += .02/std::sqrt(double(n))*(double(random())/(random.max)()-.5);
                append(std::move(x));
            }
            if (dim < k) throw std::runtime_error("Rank-deficient TDHF seed space");

            constexpr double tolerance = 1.e-10;
            VectorXd last;
            for (int iteration = 0; iteration < 200; ++iteration) {
                check(h);
                if (dim > computed) {
                    products(h, basis.middleCols(computed,dim-computed),
                        aBasis.middleCols(computed,dim-computed),bBasis.middleCols(computed,dim-computed));
                    computed = dim;
                }
                const auto v = basis.leftCols(dim), av = aBasis.leftCols(dim), bv = bBasis.leftCols(dim);
                const MatrixXd a = projected(v.transpose()*av), b = projected(v.transpose()*bv);
                // In the same subspace for P = X+Y and Q = X-Y, the
                // projected equations retain the dense TDHF metric.
                const auto small = CIS::solveSymmetricTDHF(a,b);
                const auto p = small.xPlusY.leftCols(k), q = small.xMinusY.leftCols(k);
                CIS::TDHFModes result{small.energies.head(k),v*p,v*q};
                const bool stable = last.size() && (last-result.energies).cwiseAbs().maxCoeff() <= tolerance;
                last = result.energies;
                MatrixXd rp = av*p + bv*p - result.xMinusY*last.asDiagonal();
                MatrixXd rq = av*q - bv*q - result.xPlusY*last.asDiagonal();
                if (!rp.allFinite() || !rq.allFinite()) throw std::runtime_error("Invalid TDHF residual");

                // Track the lowest eigenvector of each stability block as
                // well. An unstable direction can be outside the first k
                // positive-frequency Ritz pairs, even for an apparently
                // converged set of bright states.
                MatrixXd guards(n,2), directions(n,2*k+2);
                Index count = 0;
                for (int t = 0; t < 2; ++t) {
                    const double sign = t ? 1. : -1.;
                    Eigen::SelfAdjointEigenSolver<MatrixXd> e(a+sign*b);
                    if (e.info() != Eigen::Success) throw std::runtime_error("TDHF stability check failed");
                    const auto u = e.eigenvectors().col(0);
                    const double theta = e.eigenvalues()[0];
                    guards.col(t) = v*u;
                    VectorXd r = av*u + sign*(bv*u) - theta*guards.col(t);
                    if (r.norm() <= tolerance) continue;
                    for (Index i = 0; i < n; ++i)
                        directions(i,count) = divide(r[i],theta-da[i]-sign*db[i]);
                    ++count;
                }
                for (Index j = 0; j < k; ++j) {
                    if (rp.col(j).norm() <= tolerance && rq.col(j).norm() <= tolerance) continue;
                    // Invert the diagonal two-by-two blocks of the coupled
                    // residual equations. The signs of the P and Q factors
                    // are different even when B happens to be diagonal.
                    const double w = last[j];
                    for (Index i = 0; i < n; ++i) {
                        const double plus = da[i]+db[i], minus = da[i]-db[i];
                        const double det = plus*minus - w*w;
                        directions(i,count) = divide(minus*rp(i,j)+w*rq(i,j),det);
                        directions(i,count+1) = divide(w*rp(i,j)+plus*rq(i,j),det);
                    }
                    count += 2;
                }
                if (!count) {
                    if (!stable) {
                        computed = 0; // Recheck with fresh products.
                        continue;
                    }
                    if (!(result.xPlusY.transpose()*result.xMinusY).isIdentity(1.e-8))
                        throw std::runtime_error("TDHF Davidson amplitudes lost metric normalization");
                    // Verify the actual response vectors independently of
                    // the projected coefficients and cached basis images.
                    MatrixXd pair(n,2*k), aPair(n,2*k), bPair(n,2*k);
                    pair << result.xPlusY, result.xMinusY;
                    products(h,pair,aPair,bPair);
                    for (Index j = 0; j < k; ++j) {
                        const VectorXd plus = aPair.col(j)+bPair.col(j)-last[j]*result.xMinusY.col(j);
                        const VectorXd minus = aPair.col(k+j)-bPair.col(k+j)-last[j]*result.xPlusY.col(j);
                        if (!(plus.norm() <= 2*tolerance && minus.norm() <= 2*tolerance))
                            throw std::runtime_error("TDHF Davidson physical residual check failed");
                    }
                    check(h);
                    return result;
                }
                if (dim+count > capacity && capacity < active) {
                    // Collapse to the current pairs and both stability
                    // directions. Recompute the images of the rotated basis.
                    dim = computed = 0;
                    for (Index j = 0; j < k; ++j) {
                        append(result.xPlusY.col(j));
                        append(result.xMinusY.col(j));
                    }
                    append(guards.col(0));
                    append(guards.col(1));
                }
                for (Index j = 0; j < count; ++j) append(directions.col(j));
                // A diagonal preconditioner can return a vector already in V.
                if (dim == computed)
                    for (Index i : order) {
                        append(VectorXd::Unit(n,i));
                        if (dim != computed) break;
                    }
                if (dim == computed || dim < k) throw CI::DavidsonConvergenceError("TDHF Davidson subspace stagnated");
            }
            throw CI::DavidsonConvergenceError("TDHF Davidson failed to converge");
        }
    }

    static std::optional<Selection> search(const Operator& h, Spectral::ExcitationLimits limits, const MatrixXd* ov)
    {
        limits.validate();
        check(h);
        using Spectral::CISAlgorithm;
        const Index n = h.size;
        if (n < 0 || n > (std::numeric_limits<int>::max)() || !h.a || !h.b)
            throw std::invalid_argument("Invalid TDHF operator");
        const bool automatic = limits.cisAlgorithm == CISAlgorithm::Automatic;
        const auto block = ov ? ElectronicBlock::UTDHF : ElectronicBlock::TDHF;
        Index target = limits.maxStates ? (std::min)(Index(limits.maxStates),n) : n;
        Index k = limits.cutoffEV ? (std::min)(target,Index(8)) : target;
        if (!n || limits.cisAlgorithm == CISAlgorithm::Dense || (target == n && !limits.cutoffEV) ||
            (automatic && !automaticDavidson(block,int(n),int(k))))
            return std::nullopt;
        if (double(n)*24.*sizeof(double) > CIWorkspaceLimit({}))
            throw std::length_error("TDHF dimension exceeds Davidson workspace");
        VectorXd da(n), db(n);
        for (Index i = 0; i < n; ++i) {
            check(h);
            da[i] = h.a(i,i);
            db[i] = h.b(i,i);
        }
        if (!da.allFinite() || !db.allFinite()) throw std::runtime_error("Invalid TDHF diagonal");
        const MatrixXd z = ov ? zeroModes(h,da,*ov) : MatrixXd(n,0);
        target = (std::min)(target,n-z.cols());
        k = (std::min)(k,target);
        const double cutoff = limits.cutoffEV ? limits.cutoffEV + 1.e-12*(std::max)(1.,limits.cutoffEV) : 0.;
        if (!k) return Selection{{},z.cols(),cutoff};
        for (;;) {
            auto modes = solve(h,z,da,db,k);
            if (k == target || (cutoff && modes.energies[k-1]*Hartree > cutoff))
                return Selection{std::move(modes),z.cols(),cutoff};
            k += (std::min)(k,target-k);
            if (automatic && !automaticDavidson(block,int(n),int(k))) return std::nullopt;
        }
    }

    std::optional<Selection> selected(const Operator& h, Spectral::ExcitationLimits limits, const MatrixXd* ov)
    {
        try {
            return search(h,limits,ov);
        } catch (const CI::DavidsonConvergenceError&) {
            check(h);
            if (limits.cisAlgorithm != Spectral::CISAlgorithm::Automatic || h.size >= denseResponseLimit) throw;
            return std::nullopt;
        }
    }
}
