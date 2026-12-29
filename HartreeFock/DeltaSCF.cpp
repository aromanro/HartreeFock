#include "DeltaSCF.h"
#include "BiorthogonalTransition.h"
#include "CISInitialGuess.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedConfigurationInteractionSingles.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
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

        double spinSquared(const UnrestrictedHartreeFock& state)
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
            if (!(tripletGap > relaxedGapToleranceHartree && singletGap > relaxedGapToleranceHartree &&
                  std::isfinite(tripletGap) && std::isfinite(singletGap)))
                throw std::runtime_error("The matched Delta-SCF singlet or triplet gap is negative or unresolved. Check the reference.");
            result.tripletSpinSquared = spin;
            result.tripletEnergyHartree = tripletGap;
            result.singletEnergyHartree = singletGap;
        }

        struct Parent {
            const HartreeFockAlgorithm& hf;
            Spectral::SpectrumReference ref;
            const RestrictedHartreeFock* rhf;
            const UnrestrictedHartreeFock* uhf;

            explicit Parent(const HartreeFockAlgorithm& parent)
                : hf(parent), ref(ElectronicSpectrum::captureReference(parent)),
                rhf(dynamic_cast<const RestrictedHartreeFock*>(&parent)),
                uhf(dynamic_cast<const UnrestrictedHartreeFock*>(&parent))
            {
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
            }

            const MatrixXd& coefficients(bool alpha) const
            {
                return rhf ? rhf->C : (alpha ? uhf->Cplus : uhf->Cminus);
            }

            OccupiedDeterminant ground() const
            {
                return { occupied(coefficients(true), ref.occupiedAlpha),
                    occupied(coefficients(false), ref.occupiedBeta) };
            }

            std::vector<CISInitialGuess> guesses(const std::vector<DeltaSCFOptions>& targets) const
            {
                std::vector<CISGuessRequest> requests;
                auto algorithm = Spectral::CISAlgorithm::Automatic;
                for (const auto& options : targets) {
                    if (!options.cisGuided) continue;
                    if (options.cisAlgorithm != Spectral::CISAlgorithm::Automatic) {
                        if (algorithm != Spectral::CISAlgorithm::Automatic && algorithm != options.cisAlgorithm)
                            throw std::invalid_argument("Guided targets must share a CIS solver.");
                        algorithm = options.cisAlgorithm;
                    }
                    std::optional<Spin> spin;
                    if (!options.autoSpin) spin = options.alpha ? Spin::Alpha : Spin::Beta;
                    requests.push_back({ options.cisRoot, spin });
                }
                return rhf ? MakeCISInitialGuesses(*rhf, requests, algorithm)
                           : MakeCISInitialGuesses(*uhf, requests, algorithm);
            }
        };

        // Keep the seeding information only while checking the promoted state
        // and any optional spin partners. The retained configurations contain
        // just the occupied columns and scalar diagnostics.
        struct Relaxation {
            RelaxedDeterminant state;
            MatrixXd c;
            const VectorXd* eps = nullptr;
            OccupiedDeterminant seed;
            Spectral::SpectrumReference excitedReference;
            double holeWeight, particleWeight;

            Relaxation(const Parent& parent, const DeltaSCFOptions& options, const CISInitialGuess* guess)
            {
                const auto& hf = parent.hf;
                const auto& ref = parent.ref;
                if (hf.terminate) throw std::runtime_error("Delta-SCF calculation cancelled");
                state.alpha = guess ? guess->spin == Spin::Alpha : options.alpha;
                const auto& selected = state.alpha ? ref.occupiedAlpha : ref.occupiedBeta;
                c = parent.coefficients(state.alpha);
                if (guess) {
                    state.cisRoot = options.cisRoot;
                    state.cisPairWeight = guess->weight;
                    state.cisEnergyHartree = guess->energyHartree;
                    state.cisAlgorithm = guess->cisAlgorithm;
                    state.hole = placeOrbital(c, guess->hole);
                    state.particle = placeOrbital(c, guess->particle);
                } else {
                    eps = parent.rhf ? &parent.rhf->eigenvals :
                        (state.alpha ? &parent.uhf->eigenvalsplus : &parent.uhf->eigenvalsminus);
                    state.hole = orbital(selected, *eps, true, options.holeOffset);
                    state.particle = orbital(selected, *eps, false, options.particleOffset);
                }

                auto up = ref.occupiedAlpha, down = ref.occupiedBeta;
                auto& promoted = state.alpha ? up : down;
                promoted[state.hole] = false;
                promoted[state.particle] = true;
                seed = { occupied(state.alpha ? c : parent.coefficients(true), up),
                    occupied(state.alpha ? parent.coefficients(false) : c, down) };
                Target target(hf, seed.alpha, seed.beta, options.tracking);
                state.energyHartree = target.optimize();
                excitedReference = ElectronicSpectrum::captureReference(target);
                const double gap = state.energyHartree - ref.energyHartree;
                // Degenerate determinants may still mix in NOCI. Validate
                // the promotion here and require a resolved gap for a line.
                if (!std::isfinite(gap) || gap < -relaxedGapToleranceHartree)
                    throw std::runtime_error("Invalid or negative Delta-SCF excitation energy. Check the reference and promotion.");

                state.occupied = { occupied(target.Cplus, target.occupiedPlus),
                    occupied(target.Cminus, target.occupiedMinus) };
                const auto& finalOccupied = state.alpha ? state.occupied.alpha : state.occupied.beta;
                const auto& S = hf.GetOverlapMatrix().matrix;
                holeWeight = character(c, eps, selected, S, finalOccupied, state.hole);
                particleWeight = character(c, eps, selected, S, finalOccupied, state.particle);
                state.spinSquared = spinSquared(target);
            }
        };
    }

    std::vector<RelaxedDeterminant> RelaxDeltaSCFTargets(const HartreeFockAlgorithm& hf,
        const std::vector<DeltaSCFOptions>& targets)
    {
        const Parent parent(hf);
        std::vector<RelaxedDeterminant> states;
        states.reserve(targets.size() + 1);
        RelaxedDeterminant ground;
        ground.occupied = parent.ground();
        ground.energyHartree = parent.ref.energyHartree;
        ground.spinSquared = parent.rhf ? 0. : spinSquared(*parent.uhf);
        states.push_back(std::move(ground));

        // Construct all requested NTOs from the same eigensystem and release
        // the CIS workspace before allocating the first excited SCF worker.
        const auto guesses = parent.guesses(targets);
        std::size_t next = 0;
        for (const auto& options : targets) {
            const auto* guess = options.cisGuided ? &guesses.at(next++) : nullptr;
            const std::string label = options.cisGuided
                ? "CIS root " + std::to_string(options.cisRoot)
                : "Manual target " + std::to_string(states.size());
            try {
                states.push_back(Relaxation(parent, options, guess).state);
            } catch (const std::invalid_argument& error) {
                throw std::invalid_argument(label + ": " + error.what());
            } catch (const std::runtime_error& error) {
                if (hf.terminate) throw;
                throw std::runtime_error(label + ": " + error.what());
            }
        }
        if (hf.terminate) throw std::runtime_error("Delta-SCF calculation cancelled");
        return states;
    }

    DeltaSCFResult CalculateDeltaSCF(const HartreeFockAlgorithm& hf, const DeltaSCFOptions& options)
    {
        const Parent parent(hf);
        if (options.estimateSinglet && !parent.rhf)
            throw std::invalid_argument("The Delta-SCF singlet estimate requires a closed-shell RHF reference.");

        const auto guesses = parent.guesses({ options });
        const Relaxation relaxed(parent, options, options.cisGuided ? &guesses.front() : nullptr);
        const auto& state = relaxed.state;
        const double gap = state.energyHartree - parent.ref.energyHartree;
        if (gap <= relaxedGapToleranceHartree)
            throw std::runtime_error("The Delta-SCF gap is unresolved at SCF precision. Try a different promotion.");
        const auto& excited = state.occupied;
        const auto ground = parent.ground();
        const auto& S = hf.GetOverlapMatrix().matrix;
        const auto& r = hf.GetMomentMatrix();
        const auto transition = ComputeBiorthogonalTransitionDipole(
            ground.alpha, ground.beta, excited.alpha, excited.beta,
            S, r.matrix, r.matrixY, r.matrixZ);

        DeltaSCFResult result;
        result.spectrum.reference = parent.ref;
        result.spectrum.cisAlgorithm = state.cisAlgorithm;
        result.excitedReference = relaxed.excitedReference;
        result.alpha = state.alpha;
        result.hole = state.hole;
        result.particle = state.particle;
        result.cisPairWeight = state.cisPairWeight;
        result.cisEnergyHartree = state.cisEnergyHartree;
        result.holeWeight = relaxed.holeWeight;
        result.particleWeight = relaxed.particleWeight;
        result.spinSquared = state.spinSquared;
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
            if (ground.alpha.cols() == ground.beta.cols()) {
                Target mirror(hf, relaxed.seed.beta, relaxed.seed.alpha, options.tracking);
                if (std::abs(mirror.optimize() - state.energyHartree) > 1.e-6)
                    throw std::runtime_error("Delta-SCF spin partners converged to different energies.");
                partner = OccupiedDeterminant{ occupied(mirror.Cplus, mirror.occupiedPlus),
                    occupied(mirror.Cminus, mirror.occupiedMinus) };
                const auto& mirrored = result.alpha ? partner->beta : partner->alpha;
                const auto& selected = result.alpha ? parent.ref.occupiedAlpha : parent.ref.occupiedBeta;
                character(relaxed.c, relaxed.eps, selected, S, mirrored, result.hole);
                character(relaxed.c, relaxed.eps, selected, S, mirrored, result.particle);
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
                estimateSinglet(*parent.rhf, relaxed.c, relaxed.eps, options.tracking, result);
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
