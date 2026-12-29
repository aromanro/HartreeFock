#include "CIDirect.h"

#include <algorithm>
#include <limits>

namespace HartreeFock::CI {
    namespace {
        constexpr Index tileSize = 128;
    }

    std::size_t Direct::workspace(int k, int na, int nb)
    {
        const double n = static_cast<double>(CIDimension(k, na, nb));
        const double m = k, pairs = m * (m + 1.) / 2.;
        double doubles = 2. * n;
        if (na + double(nb) == 2.) doubles += 6. * m * m;
        else if (na + double(nb) > 2.) {
            // One packed integral matrix, two pair tiles, index and h tables,
            // and space for Eigen's matrix-product packing buffers.
            const double b = (std::min)(n, double(tileSize));
            doubles += 2. * m * m + 2. * pairs * pairs + 4. * pairs * b;
        }
        return checkedBytes(sizeof(double) * doubles, (std::numeric_limits<std::size_t>::max)());
    }

    Direct::Direct(const CIIntegrals& integrals, const Space& s)
        : in(integrals), space(s),
          electrons(static_cast<int>(s.alpha.occ.front().size() + s.beta.occ.front().size()))
    {
        check(space.stop);
        if (electrons <= 2) return;
        const int k = space.k, count = k * (k + 1) / 2;
        pair.resize(k,k);
        one.resize(count);
        halfERI.resize(count,count);
        int index = 0;
        for (int p = 0; p < k; ++p) {
            check(space.stop);
            for (int q = 0; q <= p; ++q, ++index) {
                pair(p,q) = pair(q,p) = index;
                // E_pq E_rs includes delta(q,r) E_ps. Subtract that
                // contraction using only the active orbitals here.
                double h = in.h(p,q);
                for (int r = 0; r < k; ++r)
                    h -= .5 * in.eri(p*k+r,r*k+q);
                one[index] = h;
                int row = 0;
                for (int r = 0; r < k; ++r)
                    for (int t = 0; t <= r; ++t)
                        halfERI(row++,index) = .5 * in.eri(r*k+t,p*k+q);
            }
        }
    }

    VectorXd Direct::diagonal() const
    {
        check(space.stop);
        const int k = space.k;
        auto sameSpin = [&](const std::vector<int>& occ) {
            double sum = 0.;
            for (int p : occ) {
                sum += in.h(p,p);
                for (int q : occ) {
                    if (q == p) break;
                    sum += in.eri(p*k+p,q*k+q) - in.eri(p*k+q,q*k+p);
                }
            }
            return sum;
        };
        VectorXd d(space.dim);
        for (Index b = 0; b < space.cols; ++b) {
            check(space.stop);
            const auto& beta = space.beta.occ[b];
            const double offset = in.core + sameSpin(beta);
            for (Index a = 0; a < space.rows; ++a) {
                if (a % 1024 == 0) check(space.stop);
                const auto& alpha = space.alpha.occ[a];
                double value = offset + sameSpin(alpha);
                for (int p : alpha)
                    for (int q : beta) value += in.eri(p*k+p,q*k+q);
                d[a + space.rows*b] = value;
            }
        }
        return d;
    }

    VectorXd Direct::twoElectrons(const VectorXd& x) const
    {
        const int k = space.k;
        const bool sameSpin = space.alpha.occ.front().size() != 1;
        const auto& occ = space.alpha.occ.front().empty() ? space.beta.occ : space.alpha.occ;
        MatrixXd X;
        if (sameSpin) {
            // Embed the unordered pairs in the antisymmetric subspace.
            X.setZero(k,k);
            for (Index i = 0; i < space.dim; ++i) {
                X(occ[i][0],occ[i][1]) = x[i];
                X(occ[i][1],occ[i][0]) = -x[i];
            }
        } else X = Eigen::Map<const MatrixXd>(x.data(),k,k);

        MatrixXd Y = in.core * X;
        Y.noalias() += in.h * X;
        Y.noalias() += X * in.h.transpose();
        // Each (rs) column holds (pq|rs) contiguous in q. No permutation
        // or duplicate K^4 storage is required for this O(K^4) product.
        for (int r = 0; r < k; ++r) {
            check(space.stop);
            for (int s = 0; s < k; ++s) {
                const Eigen::Map<const MatrixXd> pq(in.eri.col(r*k+s).data(),k,k);
                Y.col(r).noalias() += pq.transpose() * X.col(s);
            }
        }
        if (!sameSpin) return Eigen::Map<VectorXd>(Y.data(),x.size());
        VectorXd y(x.size());
        for (Index i = 0; i < space.dim; ++i) y[i] = Y(occ[i][0],occ[i][1]);
        return y;
    }

    VectorXd Direct::apply(const VectorXd& x) const
    {
        check(space.stop);
        if (x.size() != space.dim) throw std::invalid_argument("Invalid direct CI vector length");
        if (electrons == 2) return twoElectrons(x);
        VectorXd y = in.core * x;
        if (!electrons) return y;
        if (electrons == 1) {
            y.noalias() += in.h * x;
            return y;
        }

        const Index width = (std::min)(tileSize, space.dim);
        MatrixXd T(one.size(),width), F(one.size(),width);
        for (Index first = 0; first < space.dim; first += width) {
            check(space.stop);
            const Index n = (std::min)(width, space.dim - first);
            T.leftCols(n).setZero();
            for (Index i = 0; i < n; ++i) {
                // Reverse each outgoing E_pq link to gather T_qp. Packing
                // adds T_pq and T_qp once, leaving the diagonal unchanged.
                space.eachLink(first+i, [&](int p, int q, Index j, int sign) {
                    T(pair(q,p),i) += sign * x[j];
                });
            }
            F.leftCols(n).noalias() = halfERI * T.leftCols(n);
            F.leftCols(n).noalias() += one * x.segment(first,n).transpose();
            for (Index i = 0; i < n; ++i) {
                space.eachLink(first+i, [&](int p, int q, Index j, int sign) {
                    y[j] += sign * F(pair(p,q),i);
                });
            }
        }
        return y;
    }
}
