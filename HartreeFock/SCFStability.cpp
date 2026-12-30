#include "Constants.h"
#include "ChemUtils.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <limits>
#include <random>

namespace HartreeFock {
    namespace {
        using Eigen::MatrixXd;
        using Eigen::VectorXd;

        // At long bonds a molecular core guess can give both atoms the
        // wrong spin even after the SCF energy is stationary. Populate the
        // two diagonal blocks in a symmetrically orthogonalized AO basis
        // using neutral ground-state spin counts, if they add up exactly.
        bool neutralFragments(const Systems::Molecule& mol, int na, int nb,
                              const MatrixXd& core, const MatrixXd& inverseRoot,
                              MatrixXd& up, MatrixXd& down)
        {
            const auto& atoms = mol.atoms;
            if (na == nb || atoms[0].Z + atoms[1].Z != unsigned(na + nb)) return false;
            std::pair<unsigned, unsigned> counts[2];
            try {
                for (int i = 0; i < 2; ++i)
                    counts[i] = Chemistry::ChemUtils::GetGroundStateElectronsForZ(atoms[i].Z);
            } catch (const std::out_of_range&) {
                return false; // No tabulated ground-state spin.
            }
            if (counts[0].first == counts[0].second || counts[1].first == counts[1].second) return false;
            // Opposite local spins. Either center may carry the majority spin.
            if (counts[0].first + counts[1].second == unsigned(na))
                std::swap(counts[1].first, counts[1].second);
            else if (counts[0].second + counts[1].first == unsigned(na))
                std::swap(counts[0].first, counts[0].second);
            else return false;

            const MatrixXd h = inverseRoot.transpose() * core * inverseRoot;
            up = MatrixXd::Zero(h.rows(), h.cols());
            down = up;
            int first = 0;
            for (int i = 0; i < 2; ++i) {
                const int n = atoms[i].CountNumberOfContractedGaussians(mol.spherical);
                const auto [a, b] = counts[i];
                if (a > unsigned(n) || b > unsigned(n)) return false;
                Eigen::SelfAdjointEigenSolver<MatrixXd> eig(h.block(first, first, n, n));
                if (eig.info() != Eigen::Success) return false;
                const auto ca = eig.eigenvectors().leftCols(a), cb = eig.eigenvectors().leftCols(b);
                up.block(first, first, n, n).noalias() = ca * ca.transpose();
                down.block(first, first, n, n).noalias() = cb * cb.transpose();
                first += n;
            }
            return true;
        }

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

    double HartreeFockAlgorithm::CalculateStable()
    {
        Stability stability{std::numeric_limits<double>::infinity()};
        const double energy = CalculateReference(&stability);
        if (terminate) converged = false;
        if ((converged && !stability.compareGuesses) || terminate || !inited ||
            maxIterations < 2 || TracksOccupations()) return energy;

        const auto& atoms = integralsRepository.getMolecule()->atoms;
        if (atoms.size() < 2) return energy;
        const bool diatomic = atoms.size() == 2;
        if (auto* r = dynamic_cast<RestrictedHartreeFock*>(this))
            return !converged ? r->RetryMolecular(stability) : energy;
        auto* u = dynamic_cast<UnrestrictedHartreeFock*>(this);
        if (!u) return energy;
        const int na = u->nrOccupiedLevelsPlus, nb = u->nrOccupiedLevelsMinus;
        if (!diatomic && (converged || na == nb || !UseDIIS)) return energy;
        if (!na || !nb || na == numberOfOrbitals || nb == numberOfOrbitals ||
            u->Cplus.cols() < na || u->Cminus.cols() < nb) return energy;
        const bool haveSolution = converged;
        converged = false;

        // An unconverged energy may use an extrapolated or stale Fock matrix.
        // Rebuild it on the last determinant before comparing solutions.
        auto determinantEnergy = [&]() {
            const MatrixXd a = SCFOccupied(u->Cplus.leftCols(na));
            const MatrixXd b = SCFOccupied(u->Cminus.leftCols(nb));
            const MatrixXd up = a * a.transpose(), down = b * b.transpose();
            MatrixXd f, g;
            BuildSCFFock(maxDIISiterations, up, f, &down, &g);
            return nuclearRepulsionEnergy + .5 * (up.cwiseProduct(f + SCFCore()).sum()
                + down.cwiseProduct(g + SCFCore()).sum());
        };
        const double bound = determinantEnergy();
        if (!std::isfinite(bound) || terminate) return energy;

        // Break the equivalence of the two ends of a stretched bond in the
        // initial guess only. The Mulliken population difference has AO blocks
        // +S11, -S22 and zero interatomic blocks. Opposite signs on the two
        // spins favor local moments without changing the electron counts.
        MatrixXd bias = MatrixXd::Zero(numberOfOrbitals, numberOfOrbitals);
        if (diatomic) {
            const int n = atoms.front().CountNumberOfContractedGaussians(integralsRepository.getMolecule()->spherical);
            const int m = numberOfOrbitals - n;
            bias.topLeftCorner(n, n) = overlapMatrix.matrix.topLeftCorner(n, n);
            bias.bottomRightCorner(m, m) = -overlapMatrix.matrix.bottomRightCorner(m, m);
            if (scfBasis) bias = (scfBasis->X.transpose() * bias * scfBasis->X).eval();
        }
        auto seed = [&](const MatrixXd& guess, double shift, int occupied, MatrixXd& ao, MatrixXd& orthogonal) {
            MatrixXd c;
            VectorXd eps;
            const MatrixXd columns = DiagonalizeSCF(guess + shift * bias, eps, c);
            ao = c.leftCols(occupied) * c.leftCols(occupied).transpose();
            if (scfBasis) orthogonal = columns.leftCols(occupied) * columns.leftCols(occupied).transpose();
        };

        // Keep both spin channels of the same solution, including its
        // canonical orbitals for subsequent post-HF calculations.
        struct Solution {
            double energy = std::numeric_limits<double>::infinity();
            double homo = 0., error = 0.;
            MatrixXd up, down, orthogonalUp, orthogonalDown, cUp, cDown;
            VectorXd epsUp, epsDown;
        } best;
        auto save = [&]() {
            best = {totalEnergy, HOMOEnergy, lastErrorEst, u->DensityMatrixPlus, u->DensityMatrixMinus,
                u->orthogonalDensityPlus, u->orthogonalDensityMinus, u->Cplus, u->Cminus,
                u->eigenvalsplus, u->eigenvalsminus};
        };
        // A very shallow saddle can lead to competing stable minima. Include
        // the downhill solution in the comparison if it already converged.
        if (haveSolution) save();
        auto tryDensity = [&]() {
            if (terminate) return;
            startFromDensity = true;
            const double trial = CalculateReference(&stability, true);
            if (!converged || terminate) return;
            converged = false;
            const double physical = determinantEnergy();
            if (physical <= bound + energyConvergenceDIIS && physical < stability.lowestSaddle &&
                trial < best.energy - energyConvergenceDIIS && std::abs(physical - trial) <= energyConvergenceDIIS)
                save();
        };
        auto tryGuess = [&](const MatrixXd& guess, double shift) {
            if (terminate) return;
            seed(guess, shift, na, u->DensityMatrixPlus, u->orthogonalDensityPlus);
            seed(guess, -shift, nb, u->DensityMatrixMinus, u->orthogonalDensityMinus);
            tryDensity();
        };
        if (!diatomic) {
            // Nearly degenerate open shells can stall on a rounded molecular
            // axis. A single core-density start enables joint spin DIIS early.
            tryGuess(SCFCore(), 0.);
        } else {
            // Keep the original recovery candidates, including the stronger
            // bias on the configured guess for competing minima.
            tryGuess(SCFCore(), .01);
            if (!haveSolution) tryGuess(SCFCore(), -.01);
            if (stability.compareGuesses || !(best.energy < stability.lowestSaddle))
                tryGuess(InitialSCFFock(), -.03);

            MatrixXd up, down;
            if (!terminate && atoms[0].Z != atoms[1].Z &&
                neutralFragments(*integralsRepository.getMolecule(), na, nb, h, V, up, down) &&
                RestoreDensity(up, na, u->DensityMatrixPlus) && RestoreDensity(down, nb, u->DensityMatrixMinus)) {
                InitSCFDensity(u->DensityMatrixPlus, u->orthogonalDensityPlus);
                InitSCFDensity(u->DensityMatrixMinus, u->orthogonalDensityMinus);
                tryDensity();
            }

            // A persistent minimum on unlike centers can depend on atom order.
            // Try both spin assignments with the strengths interchanged only
            // if the standard guesses did not lower the original solution.
            if (haveSolution && atoms[0].Z != atoms[1].Z && best.energy == energy && !terminate) {
                const MatrixXd initial = InitialSCFFock();
                for (double shift : {.01, -.01}) tryGuess(initial, shift);
                for (double shift : {.03, -.03}) tryGuess(SCFCore(), shift);
            }
        }

        converged = false;
        if (terminate || !(best.energy < stability.lowestSaddle)) return GetTotalEnergy();
        totalEnergy = best.energy;
        HOMOEnergy = best.homo;
        lastErrorEst = best.error;
        u->DensityMatrixPlus.swap(best.up);
        u->DensityMatrixMinus.swap(best.down);
        u->orthogonalDensityPlus.swap(best.orthogonalUp);
        u->orthogonalDensityMinus.swap(best.orthogonalDown);
        u->Cplus.swap(best.cUp);
        u->Cminus.swap(best.cDown);
        u->eigenvalsplus.swap(best.epsUp);
        u->eigenvalsminus.swap(best.epsDown);
        u->diisPlus.Clear();
        u->diisMinus.Clear();
        converged = !terminate;
        return GetTotalEnergy();
    }

    bool HartreeFockAlgorithm::RestartUnstableReference(Stability& stability)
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
        const bool diatomic = u && integralsRepository.getMolecule()->atoms.size() == 2;
        constexpr int initialLimit = 20;
        const int limit = (std::min)(n, diatomic ? 2 * initialLimit : initialLimit);
        Eigen::SelfAdjointEigenSolver<MatrixXd> eig;
        VectorXd step;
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
            const double remainder = y.norm();
            const bool done = count == limit || remainder < 1.e-11;
            if (done || count == initialLimit) {
                eig.compute(projected.topLeftCorner(count, count).selfadjointView<Eigen::Upper>());
                if (eig.info() != Eigen::Success || !eig.eigenvalues().allFinite())
                    throw std::runtime_error("SCF stability diagonalization failed.");
                const auto v = eig.eigenvectors().col(0);
                step = scale.cwiseProduct(q * v);
                const double lambda = eig.eigenvalues()[0];
                const double tolerance = 1.e-7 * step.squaredNorm();
                if (lambda < -tolerance) {
                    if (count > initialLimit) stability.compareGuesses = true;
                    break;
                }
                // The Ritz residual is the last Lanczos remainder times the
                // last eigenvector component. Extend when this uncertainty
                // overlaps the low-curvature range, including negative modes.
                constexpr double soft = 1.e-3;
                if (done || remainder * std::abs(v[count - 1]) <= lambda - soft * step.squaredNorm()) {
                    // One zero mode can simply rotate a broken-symmetry
                    // solution around the bond. A second soft direction can
                    // accompany a crossing between distinct local minima.
                    // Only the negative-curvature test above marks a saddle.
                    if (diatomic && count >= 2 && lambda <= soft * step.squaredNorm()) {
                        const VectorXd second = scale.cwiseProduct(q * eig.eigenvectors().col(1));
                        if (eig.eigenvalues()[1] < soft * second.squaredNorm())
                            stability.compareGuesses = true;
                    }
                    return false;
                }
            }
            basis.col(count) = y / remainder;
        }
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
