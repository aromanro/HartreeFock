#include "NOCIKernel.h"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace HartreeFock::NOCIDetail {
    namespace {
        using Eigen::Index;
        using Eigen::MatrixXd;
        using SpatialIntegrals = GaussianIntegrals::IntegralsRepository::SpatialIntegrals;

        void checkCancelled(const std::atomic_bool* cancel)
        {
            if (cancel && *cancel) throw std::runtime_error("NOCI integral transformation cancelled");
        }

        // (L_i R_j | L_k R_l) has ordered occupied pairs. Applying the AO
        // transform separately to each pair keeps only a packed AO by
        // occupied-pair intermediate. Reuse it for every spin rotation.
        MatrixXd crossIntegrals(const MatrixXd& left, const MatrixXd& right,
            const SpatialIntegrals& eri, const std::atomic_bool* cancel)
        {
            const Index n = left.rows(), occ = left.cols();
            if (occ < 2) return {};
            constexpr Index maxElements = (std::numeric_limits<Index>::max)() / static_cast<Index>(sizeof(double));
            if (n <= 0 || n > maxElements / n || occ > maxElements / occ)
                throw std::length_error("NOCI orbital dimensions overflow");
            const Index pairs = n * (n + 1) / 2, count = occ * occ;
            if (count > maxElements / count || pairs > maxElements / count)
                throw std::length_error("NOCI occupied integral dimensions overflow");

            MatrixXd half(count, pairs);
            MatrixXd input(n, n), work(n, occ), pair(occ, occ);
            auto contract = [&]() {
                work.noalias() = input * right;
                pair.noalias() = left.transpose() * work;
                return Eigen::Map<const Eigen::VectorXd>(pair.data(), count);
            };
            Index k = 0;
            for (int p = 0; p < n; ++p) {
                checkCancelled(cancel);
                for (int q = 0; q <= p; ++q) {
                    for (int i = 0; i < n; ++i)
                        for (int j = 0; j <= i; ++j)
                            input(i, j) = input(j, i) = eri(i, j, p, q);
                    half.col(k++) = contract();
                }
            }

            MatrixXd two(count, count);
            for (Index col = 0; col < count; ++col) {
                checkCancelled(cancel);
                k = 0;
                for (Index i = 0; i < n; ++i)
                    for (Index j = 0; j <= i; ++j)
                        input(i, j) = input(j, i) = half(col, k++);
                two.col(col) = contract();
            }
            if (!two.allFinite())
                throw std::runtime_error("Invalid NOCI electron repulsion integrals");
            return two;
        }
    }

    TransitionDetail::ProjectedPair ComputePair(const OccupiedDeterminant& bra,
        const OccupiedDeterminant& ket, const MatrixXd& S, const MatrixXd& h,
        const MatrixXd& x, const MatrixXd& y, const MatrixXd& z, const SpatialIntegrals& eri,
        double constant, const std::atomic_bool* cancel)
    {
        checkCancelled(cancel);
        for (const auto* op : { &S, &h, &x, &y, &z })
            if (!S.rows() || op->rows() != S.rows() || op->cols() != S.rows())
                throw std::invalid_argument("Incompatible NOCI AO operator dimensions");
        const Index a = bra.alpha.cols(), b = bra.beta.cols();
        if (a + b == 0 || ket.alpha.cols() != a || ket.beta.cols() != b)
            throw std::invalid_argument("NOCI determinants must have matching spin populations");
        auto join = [&](const OccupiedDeterminant& d) {
            MatrixXd combined(S.rows(), a + b);
            combined.leftCols(a) = TransitionDetail::normalized(d.alpha, S);
            combined.rightCols(b) = TransitionDetail::normalized(d.beta, S);
            return combined;
        };
        const auto left = join(bra), right = join(ket);
        TransitionDetail::PairOperators op;
        op.metric = left.transpose() * S * right;
        op.x = left.transpose() * x * right;
        op.y = left.transpose() * y * right;
        op.z = left.transpose() * z * right;
        op.core = left.transpose() * h * right;
        op.constant = constant;
        op.repulsion = crossIntegrals(left, right, eri, cancel);
        return TransitionDetail::projectPair(op, a, cancel);
    }
}
