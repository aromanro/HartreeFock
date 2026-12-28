#include "BiorthogonalTransition.h"
#include "TransitionOverlap.h"

#include <Eigen/Cholesky>
#include <Eigen/LU>
#include <Eigen/SVD>
#include <cmath>
#include <stdexcept>

namespace HartreeFock {
    namespace TransitionDetail {
        using Eigen::MatrixXd;
        using Eigen::VectorXd;

        MatrixXd normalized(const MatrixXd& c, const MatrixXd& S)
        {
            if (c.cols() > S.rows() || (c.rows() != S.rows() && (c.cols() || c.rows())))
                throw std::invalid_argument("Incompatible Delta-SCF spin populations or AO dimensions");
            if (!c.cols()) return MatrixXd(S.rows(), 0);
            const MatrixXd gram = c.transpose() * S * c;
            if (!gram.allFinite() || !gram.isIdentity(1.e-7))
                throw std::invalid_argument("Delta-SCF occupied orbitals must be orthonormal in the AO metric");

            // Remove remaining roundoff while preserving the determinant phase.
            Eigen::LLT<MatrixXd> factor(gram);
            if (factor.info() != Eigen::Success)
                throw std::invalid_argument("Linearly dependent Delta-SCF occupied orbitals");
            return factor.matrixL().solve(c.transpose()).transpose();
        }

        void validateOperators(const MatrixXd& S, const MatrixXd& x, const MatrixXd& y, const MatrixXd& z)
        {
            for (const auto* op : { &S, &x, &y, &z })
                if (!S.rows() || op->rows() != S.rows() || op->cols() != S.rows() ||
                    !op->allFinite() || !op->isApprox(op->transpose(), 1.e-10))
                    throw std::invalid_argument("Invalid Delta-SCF AO overlap or position matrices");
            if (S.llt().info() != Eigen::Success)
                throw std::invalid_argument("Delta-SCF requires a positive definite overlap matrix");
        }

        CorrespondingOrbitals::CorrespondingOrbitals(const MatrixXd& overlap)
        {
            if (!overlap.allFinite())
                throw std::invalid_argument("Invalid occupied-orbital overlap");
            Eigen::JacobiSVD<MatrixXd, Eigen::ComputeFullU | Eigen::ComputeFullV> svd(overlap);
            if (svd.info() != Eigen::Success || !svd.singularValues().allFinite() ||
                svd.singularValues().maxCoeff() > 1. + 1.e-7)
                throw std::runtime_error("Invalid Delta-SCF corresponding orbitals");

            // Amos-Hall corresponding orbitals. Both orthogonal rotations
            // contribute a sign, including when a singular value vanishes.
            u = svd.matrixU();
            v = svd.matrixV();
            const double phase = std::copysign(1., u.determinant() * v.determinant());
            sigma = svd.singularValues();

            // Signed products omitting k. Division by sigma[k] would destroy
            // the finite transition moment of an exactly orthogonal excitation.
            const auto n = sigma.size();
            cofactor.resize(n);
            determinant = phase;
            for (Eigen::Index k = 0; k < n; ++k) {
                cofactor[k] = determinant;
                determinant *= sigma[k];
            }
            double suffix = 1.;
            for (Eigen::Index k = n; k-- > 0;) {
                cofactor[k] *= suffix;
                suffix *= sigma[k];
            }
        }
    }

    using Eigen::MatrixXd;
    namespace {
        struct SpinContribution {
            double overlap = 1.;
            Vector3D<double> projected;
        };

        SpinContribution channel(const MatrixXd& ground, const MatrixXd& target,
            const MatrixXd& S, const MatrixXd& x, const MatrixXd& y, const MatrixXd& z)
        {
            const auto n = ground.cols();
            if (target.cols() != n || n > S.rows() ||
                (ground.rows() != S.rows() && (n || ground.rows())) ||
                (target.rows() != S.rows() && (n || target.rows())))
                throw std::invalid_argument("Incompatible Delta-SCF spin populations or AO dimensions");
            if (!n) return {};

            const MatrixXd c0 = TransitionDetail::normalized(ground, S), c1 = TransitionDetail::normalized(target, S);
            const MatrixXd overlap = c0.transpose() * S * c1;
            const TransitionDetail::CorrespondingOrbitals orbitals(overlap);
            // cofactor[k] * sigma[k] = determinant. Subtract the ground
            // contribution inside the contraction to cancel the origin term.
            const MatrixXd left = c0 * orbitals.u;
            const MatrixXd right = c1 * orbitals.v - left * orbitals.sigma.asDiagonal();
            auto moment = [&](const MatrixXd& r) {
                return -orbitals.cofactor.dot((left.transpose() * (r * right)).diagonal());
            };
            return { orbitals.determinant, { moment(x), moment(y), moment(z) } };
        }
    }

    BiorthogonalTransition ComputeBiorthogonalTransitionDipole(
        const MatrixXd& alpha0, const MatrixXd& beta0,
        const MatrixXd& alpha1, const MatrixXd& beta1,
        const MatrixXd& S, const MatrixXd& x, const MatrixXd& y, const MatrixXd& z)
    {
        TransitionDetail::validateOperators(S, x, y, z);
        const auto a = channel(alpha0, alpha1, S, x, y, z);
        const auto b = channel(beta0, beta1, S, x, y, z);
        const double overlap = a.overlap * b.overlap;
        const double norm2 = (1. - overlap) * (1. + overlap);
        if (!(norm2 > 1.e-10))
            throw std::runtime_error("Delta-SCF target collapsed onto the ground determinant");

        // The nuclear dipole is constant at this geometry and cancels in
        // <0|mu|1> - <0|1><0|mu|0>. Each spectator spin supplies its overlap.
        const auto dipole = (a.projected * b.overlap + b.projected * a.overlap) / std::sqrt(norm2);
        if (!std::isfinite(dipole.X) || !std::isfinite(dipole.Y) || !std::isfinite(dipole.Z))
            throw std::runtime_error("Non-finite Delta-SCF transition moment");
        return { overlap, dipole };
    }

}
