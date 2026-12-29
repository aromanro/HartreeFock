#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <random>

namespace HartreeFock {
    namespace {
        using Eigen::MatrixXd;
        using Eigen::VectorXd;

        struct Channel {
            MatrixXd occupied, virtuals;
            int offset, size;

            void init(const MatrixXd& c, int count, const VectorXd& energies, int start, VectorXd& gaps)
            {
                occupied = c.leftCols(count);
                virtuals = c.rightCols(c.cols() - count);
                offset = start;
                size = int(virtuals.cols()) * count;
                for (int i = 0; i < count; ++i)
                    gaps.segment(offset + i * virtuals.cols(), virtuals.cols()) =
                        energies.tail(virtuals.cols()).array() - energies[i];
            }

            MatrixXd change(const VectorXd& step) const
            {
                if (!size) return MatrixXd::Zero(occupied.rows(), occupied.cols());
                return virtuals * Eigen::Map<const MatrixXd>(step.data() + offset, virtuals.cols(), occupied.cols());
            }

            MatrixXd response(const VectorXd& step) const
            {
                const MatrixXd half = change(step) * occupied.transpose();
                return half + half.transpose();
            }

            void project(const MatrixXd& df, VectorXd& product) const
            {
                const MatrixXd block = virtuals.transpose() * df * occupied;
                product.segment(offset, size) += Eigen::Map<const VectorXd>(block.data(), size);
            }

            MatrixXd perturbedDensity(const VectorXd& step) const
            {
                if (!size) return occupied * occupied.transpose();
                const auto k = Eigen::Map<const MatrixXd>(step.data() + offset, virtuals.cols(), occupied.cols());
                const MatrixXd c = occupied + virtuals * k;
                // The Gram matrix in either SCF metric is I + K'K.
                const Eigen::LLT<MatrixXd> gram(MatrixXd::Identity(k.cols(), k.cols()) + k.transpose() * k);
                return c * gram.solve(c.transpose());
            }
        };
    }

    bool HartreeFockAlgorithm::RestartUnstableReference()
    {
        auto* r = dynamic_cast<RestrictedHartreeFock*>(this);
        auto* u = dynamic_cast<UnrestrictedHartreeFock*>(this);
        if (!r && !u) throw std::logic_error("Unsupported SCF stability reference.");
        const int na = r ? r->nrOccupiedLevels : u->nrOccupiedLevelsPlus;
        const int nb = u ? u->nrOccupiedLevelsMinus : 0;
        const int n = na * (numberOfOrbitals - na) + nb * (numberOfOrbitals - nb);
        if (!n) return false;
        Channel a, b;
        VectorXd gaps(n);
        a.init(SCFOccupied(r ? r->C : u->Cplus), na, r ? r->eigenvals : u->eigenvalsplus, 0, gaps);
        if (u) b.init(SCFOccupied(u->Cminus), nb, u->eigenvalsminus, a.size, gaps);

        // Screen the real orbital Hessian (A+B) by Lanczos. A congruence
        // with inverse square-root orbital gaps preserves negative curvature
        // while keeping tight core orbitals from dominating the spectrum.
        // Use the physical Fock operator, without projection or DIIS. Each
        // product costs one SCF build, with no additional four-index table.
        const VectorXd scale = gaps.cwiseMax(.01).cwiseSqrt().cwiseInverse();
        const int limit = (std::min)(n, 20);
        MatrixXd basis(n, limit), projected(limit, limit);
        std::mt19937 generator(1729);
        std::normal_distribution<double> normal;
        for (int i = 0; i < n; ++i) basis(i, 0) = normal(generator);
        basis.col(0).normalize();
        int count = 0;
        for (int i = 0; i < limit; ++i) {
            if (terminate) return false;
            const VectorXd x = scale.cwiseProduct(basis.col(i));
            VectorXd y = gaps.cwiseProduct(x);
            MatrixXd f, g;
            if (u) {
                const MatrixXd beta = b.response(x);
                BuildSCFFock(maxDIISiterations, a.response(x), f, &beta, &g);
                b.project(g - SCFCore(), y);
            } else BuildSCFFock(maxDIISiterations, 2. * a.response(x), f);
            a.project(f - SCFCore(), y);
            y.array() *= scale.array();
            count = i + 1;
            const auto q = basis.leftCols(count);
            auto column = projected.col(i).head(count);
            column.noalias() = q.transpose() * y;
            y.noalias() -= q * column;
            y -= q * (q.transpose() * y).eval();
            if (count == limit || y.norm() < 1.e-11) break;
            basis.col(count) = y.normalized();
        }
        const Eigen::SelfAdjointEigenSolver<MatrixXd> eig(
            projected.topLeftCorner(count, count).selfadjointView<Eigen::Upper>());
        if (eig.info() != Eigen::Success || !eig.eigenvalues().allFinite())
            throw std::runtime_error("SCF stability diagonalization failed.");
        VectorXd step = scale.cwiseProduct(basis.leftCols(count) * eig.eigenvectors().col(0));
        // Test the Rayleigh quotient in physical units. Degenerate rotations
        // and SCF roundoff must not trigger symmetry breaking.
        if (eig.eigenvalues()[0] >= -1.e-7 * step.squaredNorm()) return false;
        // Give weak instabilities a finite displacement before DIIS can
        // return to the same saddle. Orthonormalization bounds the largest
        // principal angle by atan(1.2). Accept only a lower, converged state.
        step *= 1.2 / step.norm();
        auto install = [&](MatrixXd& ao, MatrixXd& orthogonal, const MatrixXd& density) {
            if (scfBasis) {
                orthogonal = density;
                ao = scfBasis->X * density * scfBasis->X.transpose();
            } else ao = density;
        };
        if (r) {
            r->diis.Clear();
            r->startFromDensity = true;
            install(r->DensityMatrix, r->orthogonalDensity, 2. * a.perturbedDensity(step));
        } else {
            u->startFromDensity = true;
            u->diisPlus.Clear();
            u->diisMinus.Clear();
            install(u->DensityMatrixPlus, u->orthogonalDensityPlus, a.perturbedDensity(step));
            install(u->DensityMatrixMinus, u->orthogonalDensityMinus, b.perturbedDensity(step));
        }
        return true;
    }
}
