#include "DeltaSCF.h"
#include "BiorthogonalTransition.h"
#include "CISInitialGuess.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedConfigurationInteractionSingles.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace HartreeFock {
    namespace {
        using Eigen::MatrixXd;
        using Eigen::VectorXd;
        using Mask = std::vector<bool>;
        using Spectral::ElectronicSpectrum;

        // A fresh SCF state uses the same nuclear geometry and AO integrals.
        // Keep the worker's cancellation flag live during all optimizations.
        class Target final : public UnrestrictedHartreeFock {
        public:
            Target(const HartreeFockAlgorithm& parent, const MatrixXd& up, const MatrixXd& down,
                OccupationTracking tracking) : cancelled(parent.terminate)
            {
                InitFromReference(parent);
                nrOccupiedLevelsPlus = static_cast<unsigned int>(up.cols());
                nrOccupiedLevelsMinus = static_cast<unsigned int>(down.cols());
                StartFromOccupied(up, down, tracking);
            }

            double Step(int iter) override
            {
                if (cancelled) throw std::runtime_error("Delta-SCF calculation cancelled");
                return UnrestrictedHartreeFock::Step(iter);
            }

            double optimize()
            {
                const double energy = Calculate();
                if (cancelled) throw std::runtime_error("Delta-SCF calculation cancelled");
                if (!converged || !std::isfinite(energy))
                    throw std::runtime_error("Delta-SCF target did not converge. Try a different promotion, tracking method or SCF mixing.");
                return energy;
            }

        private:
            const std::atomic_bool& cancelled;
        };

        MatrixXd occupied(const MatrixXd& c, const Mask& mask)
        {
            if (c.cols() != static_cast<Eigen::Index>(mask.size()) || c.rows() != c.cols() || !c.allFinite())
                throw std::invalid_argument("Invalid Delta-SCF orbital coefficients");

            MatrixXd block(c.rows(), std::count(mask.begin(), mask.end(), true));
            int k = 0;
            for (int i = 0; i < c.cols(); ++i)
                if (mask[i]) block.col(k++) = c.col(i);
            return block;
        }

        // Rank within a spin's occupied or virtual levels, even with holes
        // in a non-Aufbau reference. Equal energies retain their MO order.
        int orbital(const Mask& mask, const VectorXd& eps, bool hole, int offset)
        {
            if (eps.size() != static_cast<Eigen::Index>(mask.size()) || !eps.allFinite())
                throw std::invalid_argument("Invalid Delta-SCF orbital energies");
            std::vector<int> levels;
            for (int i = 0; i < eps.size(); ++i)
                if (mask[i] == hole) levels.push_back(i);
            if (offset < 0 || static_cast<size_t>(offset) >= levels.size())
                throw std::invalid_argument(hole ?
                    "No occupied orbital at this HOMO offset for the selected spin." :
                    "No virtual orbital at this LUMO offset for the selected spin.");
            std::stable_sort(levels.begin(), levels.end(), [&](int a, int b) {
                return hole ? eps[a] > eps[b] : eps[a] < eps[b];
            });
            return levels[offset];
        }

        // A Householder reflection places the NTO (up to phase) in the
        // column of its largest component. The remaining columns form an
        // orthonormal complement in the same occupied or virtual space.
        int placeOrbital(MatrixXd& c, VectorXd v)
        {
            Eigen::Index index;
            v.cwiseAbs().maxCoeff(&index);
            v[index] += std::copysign(1., v[index]);
            v.normalize();
            const VectorXd direction = c * v;
            c.noalias() -= 2. * direction * v.transpose();
            return static_cast<int>(index);
        }

        // A converged determinant can still describe a different excitation.
        // Compare occupied-space projections in the parent orbital basis.
        // Compare degenerate shells together only for canonical orbitals.
        // A guided target is a specific direction with no orbital energy.
        double character(const MatrixXd& parent, const VectorXd* eps, const Mask& mask,
            const MatrixXd& S, const MatrixXd& finalOccupied, int index)
        {
            const bool hole = mask[index];
            const MatrixXd projection = parent.transpose() * S * finalOccupied;
            double weight = 0., competitor = 0.;
            for (int p = 0; p < parent.cols(); ++p) {
                if (mask[p] != hole) continue;
                const double pop = projection.row(p).squaredNorm();
                const double change = hole ? 1. - pop : pop;
                if (p == index || (eps && std::abs((*eps)[p] - (*eps)[index]) < 1.e-7)) weight += change;
                else competitor = (std::max)(competitor, change);
            }
            if (!std::isfinite(weight) || weight < 1.e-6 || weight + 1.e-7 < competitor)
                throw std::runtime_error(hole ?
                    "Delta-SCF lost the requested hole. Check the target or try another tracking method." :
                    "Delta-SCF lost the promoted electron. Check the target or try another tracking method.");
            return weight;
        }

        double spinSquared(const Target& state)
        {
            const double spin = UnrestrictedConfigurationInteractionSingles(state).getGroundStateSpinSquared();
            if (!std::isfinite(spin)) throw std::runtime_error("Invalid Delta-SCF spin expectation");
            return spin;
        }

        void estimateSinglet(const RestrictedHartreeFock& parent, const MatrixXd& c,
            const VectorXd* eps, OccupationTracking tracking, DeltaSCFResult& result)
        {
            // The companion keeps the alpha electron in i, removes its beta
            // partner and adds an alpha electron in a. This is the SAME i,a
            // pair as the mixed determinant, even for a non-frontier target.
            const auto& ref = result.spectrum.reference;
            auto up = ref.occupiedAlpha, down = ref.occupiedBeta;
            up[result.particle] = true;
            down[result.hole] = false;
            Target triplet(parent, occupied(c, up), occupied(c, down), tracking);
            const double energy = triplet.optimize();
            const auto& S = parent.GetOverlapMatrix().matrix;
            character(c, eps, ref.occupiedAlpha, S,
                occupied(triplet.Cplus, triplet.occupiedPlus), result.particle);
            character(c, eps, ref.occupiedBeta, S,
                occupied(triplet.Cminus, triplet.occupiedMinus), result.hole);
            const double spin = spinSquared(triplet);
            // Require a mixed determinant near <S^2>=1 and its high-spin
            // companion near 2. This diagnostic cannot prove spin purity.
            if (std::abs(result.spinSquared - 1.) > .5 || std::abs(spin - 2.) > .5)
                throw std::runtime_error("Spin contamination makes the Delta-SCF singlet estimate unreliable.");
            const double tripletGap = energy - ref.energyHartree;
            const double singletGap = 2. * result.spectrum.transitions.front().energy - tripletGap;
            if (!(tripletGap > 0. && singletGap > 0. && std::isfinite(singletGap)))
                throw std::runtime_error("The matched Delta-SCF singlet or triplet gap is nonpositive. Check the reference.");
            result.tripletSpinSquared = spin;
            result.tripletEnergyHartree = tripletGap;
            result.singletEnergyHartree = singletGap;
        }
    }

    DeltaSCFResult CalculateDeltaSCF(const HartreeFockAlgorithm& hf, const DeltaSCFOptions& options)
    {
        DeltaSCFResult result;
        auto& ref = result.spectrum.reference;
        ref = ElectronicSpectrum::captureReference(hf);
        const auto* rhf = dynamic_cast<const RestrictedHartreeFock*>(&hf);
        const auto* uhf = dynamic_cast<const UnrestrictedHartreeFock*>(&hf);
        if (!rhf && !uhf) throw std::invalid_argument("Unsupported Delta-SCF reference");
        // The general SCF drivers can clamp occupations to fit a small basis.
        // A promotion must preserve the actual electron count of the system.
        const auto& mol = *hf.integralsRepository.getMolecule();
        const auto nAlpha = rhf ? rhf->nrOccupiedLevels : uhf->nrOccupiedLevelsPlus;
        const auto nBeta = rhf ? rhf->nrOccupiedLevels : uhf->nrOccupiedLevelsMinus;
        if (nAlpha + nBeta != mol.ElectronsNumber() ||
            ((mol.alphaElectrons || mol.betaElectrons) &&
                (nAlpha != mol.alphaElectrons || nBeta != mol.betaElectrons)))
            throw std::invalid_argument("Delta-SCF requires a reference with the requested electron and spin counts.");
        if (options.estimateSinglet && !rhf)
            throw std::invalid_argument("The Delta-SCF singlet estimate requires a closed-shell RHF reference.");

        const auto& ca = rhf ? rhf->C : uhf->Cplus;
        const auto& cb = rhf ? rhf->C : uhf->Cminus;
        MatrixXd rotated;
        const VectorXd* eps = nullptr;
        if (options.cisGuided) {
            std::optional<Spin> spin;
            if (!options.autoSpin) spin = options.alpha ? Spin::Alpha : Spin::Beta;
            const auto guess = rhf ? MakeCISInitialGuess(*rhf, options.cisRoot, spin)
                                   : MakeCISInitialGuess(*uhf, options.cisRoot, spin);
            result.alpha = guess.spin == Spin::Alpha;
            result.cisPairWeight = guess.weight;
            result.cisEnergyHartree = guess.energyHartree;
            rotated = result.alpha ? ca : cb;
            result.hole = placeOrbital(rotated, guess.hole);
            result.particle = placeOrbital(rotated, guess.particle);
        } else {
            result.alpha = options.alpha;
            eps = rhf ? &rhf->eigenvals : (result.alpha ? &uhf->eigenvalsplus : &uhf->eigenvalsminus);
            const auto& mask = result.alpha ? ref.occupiedAlpha : ref.occupiedBeta;
            result.hole = orbital(mask, *eps, true, options.holeOffset);
            result.particle = orbital(mask, *eps, false, options.particleOffset);
        }

        const auto& c = options.cisGuided ? rotated : (result.alpha ? ca : cb);
        const auto& selected = result.alpha ? ref.occupiedAlpha : ref.occupiedBeta;
        auto up = ref.occupiedAlpha, down = ref.occupiedBeta;
        auto& promoted = result.alpha ? up : down;
        promoted[result.hole] = false;
        promoted[result.particle] = true;
        const OccupiedDeterminant seed{ occupied(result.alpha ? c : ca, up),
            occupied(result.alpha ? cb : c, down) };
        Target target(hf, seed.alpha, seed.beta, options.tracking);
        const double gap = target.optimize() - ref.energyHartree;
        result.excitedReference = ElectronicSpectrum::captureReference(target);
        const OccupiedDeterminant ground{ occupied(ca, ref.occupiedAlpha), occupied(cb, ref.occupiedBeta) };
        const OccupiedDeterminant excited{ occupied(target.Cplus, target.occupiedPlus),
            occupied(target.Cminus, target.occupiedMinus) };
        const auto& S = hf.GetOverlapMatrix().matrix;
        const auto& r = hf.GetMomentMatrix();
        const auto transition = ComputeBiorthogonalTransitionDipole(
            ground.alpha, ground.beta, excited.alpha, excited.beta,
            S, r.matrix, r.matrixY, r.matrixZ);
        if (!std::isfinite(gap) || gap <= 0.)
            throw std::runtime_error("Delta-SCF excitation energy must be positive. Check the reference and promotion.");

        const auto& finalOccupied = result.alpha ? excited.alpha : excited.beta;
        result.holeWeight = character(c, eps, selected, S, finalOccupied, result.hole);
        result.particleWeight = character(c, eps, selected, S, finalOccupied, result.particle);
        result.spinSquared = spinSquared(target);
        result.overlap = transition.overlap;
        result.determinantDipole = transition.dipole;

        Spectral::ElectronicTransition line;
        line.energy = gap;
        line.transitionDipole = transition.dipole;
        if (options.spinAdaptDipole) {
            std::optional<OccupiedDeterminant> partner;
            // At M=0 the spin-reversed promotion belongs to the same sector.
            // Relax it independently, preserving the NTO direction for guided
            // runs. At nonzero M the spin reversal changes the populations,
            // so only the spin-rotation expansion enters the projection.
            if (nAlpha == nBeta) {
                Target mirror(hf, seed.beta, seed.alpha, options.tracking);
                const double mirrorGap = mirror.optimize() - ref.energyHartree;
                if (std::abs(mirrorGap - gap) > 1.e-6)
                    throw std::runtime_error("Delta-SCF spin partners converged to different energies.");
                partner = OccupiedDeterminant{ occupied(mirror.Cplus, mirror.occupiedPlus),
                    occupied(mirror.Cminus, mirror.occupiedMinus) };
                const auto& mirrored = result.alpha ? partner->beta : partner->alpha;
                character(c, eps, selected, S, mirrored, result.hole);
                character(c, eps, selected, S, mirrored, result.particle);
            }
            const auto projected = ComputeSpinProjectedTransitionDipole(ground, excited,
                S, r.matrix, r.matrixY, r.matrixZ, partner ? &*partner : nullptr, &hf.terminate);
            if (partner && std::abs(*projected.info.partnerOverlap) < 1. - 1.e-5)
                throw std::runtime_error("Delta-SCF spin partners converged to different projected states.");
            result.spinProjection = projected.info;
            line.transitionDipole = projected.dipole;
        }
        if (!std::isfinite(line.getOscillatorStrength()))
            throw std::runtime_error("Non-finite Delta-SCF oscillator strength");
        result.spectrum.transitions.push_back(line);
        if (options.estimateSinglet) {
            try {
                estimateSinglet(*rhf, c, eps, options.tracking, result);
            } catch (const std::runtime_error& error) {
                if (hf.terminate) throw;
                throw std::runtime_error(std::string("Singlet estimate failed. ") + error.what() +
                    " Turn off the estimate to calculate the transition without a singlet energy.");
            }
        }
        if (hf.terminate) throw std::runtime_error("Delta-SCF calculation cancelled");
        return result;
    }
}
