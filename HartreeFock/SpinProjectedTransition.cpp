#include "SpinProjectedTransition.h"
#include "TransitionOverlap.h"

#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace HartreeFock {
    namespace {
        using Eigen::Index;
        using Eigen::MatrixXd;

        struct Rotation {
            double c, s, weight;

            // Matrix of a spin-free operator between the bra and R_y(theta)
            // times the ket. Columns and rows are ordered alpha, then beta.
            MatrixXd apply(MatrixXd op, Index a) const
            {
                const Index b = op.rows() - a;
                op.topLeftCorner(a, a) *= c;
                op.topRightCorner(a, b) *= -s;
                op.bottomLeftCorner(b, a) *= s;
                op.bottomRightCorner(b, b) *= c;
                return op;
            }
        };

        // For S = |M|, d^S_MM(theta) = cos(theta/2)^(2S). Integrating out
        // both azimuths gives (2S+1) integral_0^1 x^S R_y(theta) dx between
        // determinants with the same M, where x = cos^2(theta/2). Each term
        // with k pairs of spin flips is proportional to x^(max(a,b)-k)(1-x)^k
        // including the weight. Gauss-Legendre is therefore exact at this order.
        std::vector<Rotation> quadrature(Index a, Index b, double spin)
        {
            const Index n = (std::max)(a, b) / 2 + 1;
            MatrixXd jacobi = MatrixXd::Zero(n, n);
            for (Index i = 1; i < n; ++i)
                jacobi(i, i - 1) = jacobi(i - 1, i) = i / std::sqrt(4. * i * i - 1.);
            Eigen::SelfAdjointEigenSolver<MatrixXd> nodes(jacobi);
            if (nodes.info() != Eigen::Success)
                throw std::runtime_error("Delta-SCF spin quadrature failed");
            std::vector<Rotation> rotations;
            for (Index i = 0; i < n; ++i) {
                const double x = .5 * (1. + nodes.eigenvalues()[i]);
                const double v = nodes.eigenvectors()(0, i);
                rotations.push_back({ std::sqrt(x), std::sqrt(1. - x),
                    (2. * spin + 1.) * v * v * std::pow(x, spin) });
            }
            return rotations;
        }

        void checkCancelled(const std::atomic_bool* cancel)
        {
            if (cancel && *cancel) throw std::runtime_error("Spin projection cancelled");
        }

        // Transform each pair of indices with the corresponding orbitals.
        // Rotate the bra/ket spin overlap on BOTH electron coordinates.
        // Pair (i, j) has column-major index i + n*j.
        double twoElectron(const MatrixXd& eri, const TransitionDetail::CorrespondingOrbitals& o,
            const Rotation& rotation, Index a, const std::atomic_bool* cancel)
        {
            const Index n = o.sigma.size();
            auto transform = [&](const double* column) -> MatrixXd {
                const Eigen::Map<const MatrixXd> input(column, n, n);
                return o.u.transpose() * rotation.apply(input, a) * o.v;
            };
            // Transpose between the two pair transformations. Only the
            // Coulomb (ii|jj) and exchange (ij|ji) terms survive the minors.
            MatrixXd half(n * n, n * n);
            for (Index k = 0; k < n * n; ++k) {
                if (k % n == 0) checkCancelled(cancel);
                const MatrixXd pair = transform(eri.col(k).data());
                half.row(k) = Eigen::Map<const Eigen::RowVectorXd>(pair.data(), n * n);
            }

            // Signed second cofactors: skip i and j without dividing by any
            // singular value. A double substitution can have zero overlap
            // and zero dipole while retaining a finite Hamiltonian coupling.
            Eigen::VectorXd suffix(n);
            suffix[n - 1] = 1.;
            for (Index k = n - 1; k > 0; --k)
                suffix[k - 1] = suffix[k] * o.sigma[k];
            double energy = 0., prefix = o.phase;
            for (Index i = 0; i + 1 < n; ++i) {
                checkCancelled(cancel);
                const MatrixXd direct = transform(half.col(i + n * i).data());
                double product = prefix;
                for (Index j = i + 1; j < n; ++j) {
                    const double exchange = transform(half.col(i + n * j).data())(j, i);
                    energy += product * suffix[j] * (direct(j, j) - exchange);
                    product *= o.sigma[j];
                }
                prefix *= o.sigma[i];
            }
            return energy;
        }

        void checkWeight(double weight)
        {
            if (!(weight > 1.e-10 && weight <= 1. + 1.e-8))
                throw std::runtime_error("Invalid Delta-SCF spin projection weight");
        }
    }

    TransitionDetail::ProjectedPair TransitionDetail::projectPair(const PairOperators& op,
        Index a, const std::atomic_bool* cancel)
    {
        const Index b = op.metric.rows() - a;
        ProjectedPair sum;
        for (const auto& rotation : quadrature(a, b, .5 * std::abs(a - b))) {
            checkCancelled(cancel);
            const MatrixXd overlap = rotation.apply(op.metric, a);
            if (!op.x.size() && !op.core.size()) {
                sum.overlap += rotation.weight * overlap.determinant();
                continue;
            }
            const CorrespondingOrbitals orbitals(overlap);
            sum.overlap += rotation.weight * orbitals.determinant;
            const MatrixXd minors = orbitals.u * orbitals.cofactor.asDiagonal() * orbitals.v.transpose();
            auto oneBody = [&](const MatrixXd& r) {
                return minors.cwiseProduct(rotation.apply(r, a)).sum();
            };
            if (op.x.size())
                sum.dipole -= Vector3D<double>(oneBody(op.x), oneBody(op.y), oneBody(op.z)) * rotation.weight;
            if (op.core.size()) {
                double energy = oneBody(op.core) + op.constant * orbitals.determinant;
                if (op.repulsion.size())
                    energy += twoElectron(op.repulsion, orbitals, rotation, a, cancel);
                sum.hamiltonian += rotation.weight * energy;
            }
        }
        if (!std::isfinite(sum.hamiltonian) || !std::isfinite(sum.overlap) || !std::isfinite(sum.dipole.Length()))
            throw std::runtime_error("Non-finite spin-projected matrix element");
        return sum;
    }

    SpinProjectedTransition ComputeSpinProjectedTransitionDipole(
        const OccupiedDeterminant& ground, const OccupiedDeterminant& target,
        const MatrixXd& S, const MatrixXd& x, const MatrixXd& y, const MatrixXd& z,
        const OccupiedDeterminant* partner, const std::atomic_bool* cancel)
    {
        checkCancelled(cancel);
        TransitionDetail::validateOperators(S, x, y, z);
        const Index a = ground.alpha.cols(), b = ground.beta.cols();
        auto prepare = [&](const OccupiedDeterminant& d) {
            if (!(a + b) || d.alpha.cols() != a || d.beta.cols() != b)
                throw std::invalid_argument("Spin projection requires matching Delta-SCF spin populations");
            MatrixXd c(S.rows(), a + b);
            c.leftCols(a) = TransitionDetail::normalized(d.alpha, S);
            c.rightCols(b) = TransitionDetail::normalized(d.beta, S);
            return c;
        };

        SpinProjectedTransition result;
        auto& info = result.info;
        info.spin = .5 * std::abs(a - b);
        const auto g = prepare(ground), t = prepare(target);

        // P is Hermitian and idempotent and commutes with the dipole, so
        // <P i|mu|P j> = <i|mu P|j>. Transform each AO operator only once.
        auto kernel = [&](const MatrixXd& bra, const MatrixXd& ket, bool moments) {
            checkCancelled(cancel);
            TransitionDetail::PairOperators op;
            op.metric = bra.transpose() * S * ket;
            auto position = [&](const MatrixXd& r) -> MatrixXd {
                // A constant origin shift cancels after orthogonalization.
                // Center early to avoid subtracting two large moments later.
                return bra.transpose() * (r - (r(0, 0) / S(0, 0)) * S) * ket;
            };
            if (moments) {
                op.x = position(x);
                op.y = position(y);
                op.z = position(z);
            }
            return TransitionDetail::projectPair(op, a, cancel);
        };

        const auto gg = kernel(g, g, true);
        info.groundWeight = gg.overlap;
        info.targetWeight = kernel(t, t, false).overlap;
        checkWeight(info.groundWeight);
        checkWeight(info.targetWeight);
        auto gt = kernel(g, t, true);
        double norm2 = info.targetWeight;
        if (partner) {
            const auto p = prepare(*partner);
            const double pp = kernel(p, p, false).overlap;
            checkWeight(pp);
            const double tp = kernel(t, p, false).overlap;
            info.partnerOverlap = tp / std::sqrt(info.targetWeight * pp);
            const double agreement = std::abs(*info.partnerOverlap);
            if (!(agreement > 1.e-8 && agreement <= 1. + 1.e-8))
                throw std::runtime_error("Cannot align the spin-projected Delta-SCF determinants");
            const double phase = std::copysign(1., tp);
            const auto gp = kernel(g, p, true);
            gt.overlap += phase * gp.overlap;
            gt.dipole += gp.dipole * phase;
            norm2 += pp + 2. * phase * tp;
        }

        // Orthogonalize within the chosen spin subspace. This also removes
        // the constant nuclear moment, including for nonorthogonal states.
        const double norm = std::sqrt(gg.overlap * norm2);
        info.overlap = gt.overlap / norm;
        const double residual = (1. - info.overlap) * (1. + info.overlap);
        if (!(residual > 1.e-10))
            throw std::runtime_error("Delta-SCF target collapsed onto the spin-projected ground state");
        result.dipole = (gt.dipole / norm - gg.dipole * (info.overlap / gg.overlap)) / std::sqrt(residual);
        if (!std::isfinite(result.dipole.Length()))
            throw std::runtime_error("Non-finite spin-projected Delta-SCF transition moment");
        checkCancelled(cancel);
        return result;
    }
}
