#include "PostHF.h"
#include "CI.h"
#include "CASSCF.h"
#include "CIDetail.h"
#include "CITracking.h"
#include "MRPT2.h"
#include "EOMCCSD.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "UnrestrictedConfigurationInteractionSingles.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <type_traits>

namespace HartreeFock {
    std::size_t CASParentCount(PostHFMethod method, const CISettings& ci,
        std::size_t spinStates, int excitations)
    {
        if (!excitations) return 1;
        // Cover the complete small sector. In larger sectors the user can
        // request all parents with a zero spectrum limit, at higher cost.
        if (excitations < 0 || spinStates <= 8) return spinStates;
        const auto count = static_cast<std::size_t>(excitations) + 3;
        const auto weights = method == PostHFMethod::CASSCF ? ci.weights.size() : 0;
        return (std::min)(spinStates, (std::max)(count, weights));
    }

    namespace {
        template<class Compute>
        auto withReference(HartreeFockAlgorithm& hf, Compute compute)
        {
            if (hf.terminate) throw std::runtime_error("Post-HF calculation cancelled");
            if (!hf.converged || !std::isfinite(hf.GetTotalEnergy()))
                throw std::runtime_error("Post-HF requires a converged Hartree-Fock reference.");
            if (auto* rhf = dynamic_cast<RestrictedHartreeFock*>(&hf)) return compute(*rhf);
            if (auto* uhf = dynamic_cast<UnrestrictedHartreeFock*>(&hf)) return compute(*uhf);
            throw std::invalid_argument("Unsupported HF reference.");
        }

        MRPT2Options ptOptions(const CISettings& ci, std::size_t workspace)
        {
            MRPT2Options o;
            o.method = ci.correction;
            o.frozenInactive = ci.frozenInactive;
            o.shift = ci.shift;
            o.shiftHartree = ci.shiftHartree;
            o.workspaceBytes = workspace;
            return o;
        }

        CIRequest ciRequest(PostHFMethod method, const CISettings& ci, int m, int na, int nb, CISize& size)
        {
            if (!IsCI(method) || m < 1 || na < 0 || nb < 0 || na > m || nb > m)
                throw std::invalid_argument("Check the CI method, basis and electron counts.");
            CIRequest request;
            constexpr std::size_t MiB = 1024 * 1024;
            if (ci.workspaceMiB < 0 || static_cast<std::size_t>(ci.workspaceMiB) >
                (std::numeric_limits<std::size_t>::max)() / MiB)
                throw std::invalid_argument("Invalid CI workspace limit.");
            request.workspaceBytes = ci.workspaceMiB * MiB;
            auto& s = request.space;
            if (method == PostHFMethod::FCI) {
                s.active.resize(m);
                std::iota(s.active.begin(), s.active.end(), 0);
            } else {
                CIText::validateLists(ci);
                s.inactive = ci.inactive;
                s.active = ci.active;
                std::vector<bool> used(m);
                for (const auto* list : {&s.inactive, &s.active})
                    for (int p : *list) {
                        if (p >= m) throw std::invalid_argument("An orbital number exceeds the chosen basis size.");
                        used[p] = true;
                    }
                for (int p = 0; p < m; ++p)
                    if (!used[p]) s.external.push_back(p);
                if (method == PostHFMethod::CASSCF) {
                    s.frozenOrbitals = ci.frozen;
                    CIText::validateWeights(ci.weights);
                }
            }
            s.nAlpha = na - static_cast<int>(s.inactive.size());
            s.nBeta = nb - static_cast<int>(s.inactive.size());
            ValidateActiveSpace(s, m, na, nb);
            const int k = static_cast<int>(s.active.size());
            const int minimum = std::abs(na - nb);
            const auto determinants = CIDimension(k, s.nAlpha, s.nBeta);
            auto spinStates = determinants;
            if (ci.twiceSpin != CISettings::allSpins) {
                const int spin = ci.twiceSpin == CISettings::minimumSpin ? minimum : ci.twiceSpin;
                const int maxSpin = (std::min)(s.nAlpha, k - s.nBeta) + (std::min)(s.nBeta, k - s.nAlpha);
                if (spin < minimum || spin > maxSpin || (spin - minimum) % 2)
                    throw std::invalid_argument("The requested spin is unavailable for these active electrons and orbitals.");
                request.twiceSpin = spin;
                // Multiplicity of S = dim(Ms=S) - dim(Ms=S+1).
                const int b = (s.nAlpha + s.nBeta - spin) / 2;
                const int a = b + spin;
                spinStates = CIDimension(k, a, b);
                if (a < k && b) spinStates -= CIDimension(k, a + 1, b - 1);
            }
            if (method == PostHFMethod::CASSCF && ci.weights.size() > spinStates)
                throw std::invalid_argument("More CASSCF weights than states in this spin sector.");
            const bool outside = na == nb &&
                (std::any_of(s.inactive.begin(), s.inactive.end(), [na](int p) { return p >= na; }) ||
                 std::any_of(s.external.begin(), s.external.end(), [na](int p) { return p < na; }));
            size = {determinants, spinStates, CIWorkspaceLimit(request), s.nAlpha + s.nBeta, k, outside};
            if (CorrectCAS(method, ci)) {
                const auto estimate = EstimateMRPT2(s, ptOptions(ci, size.workspaceLimit));
                size.ptPatterns = estimate.patterns;
                size.ptWorkspace = estimate.workspaceBytes;
            }
            return request;
        }

        // Excited roots count positive gaps in the selected spin sector, even
        // for forbidden transitions. A degenerate lowest group may require
        // more eigenvectors than the number of requested lines plus one.
        CIResult ciStates(HartreeFockAlgorithm& hf, PostHFMethod method, const CISettings& ci,
            Spectral::ExcitationLimits limits, bool moments, CISummary* summary = nullptr,
            const Eigen::MatrixXd* initial = nullptr, bool tracking = false)
        {
            const auto* mol = hf.integralsRepository.getMolecule();
            if (!mol) throw std::invalid_argument("Missing CI reference molecule.");
            CISize size;
            auto request = ciRequest(method, ci, hf.numberOfOrbitals, mol->alphaElectrons, mol->betaElectrons, size);
            request.wantTransitionMoments = moments;
            const bool unlimited = moments && !limits.maxStates;
            if (!moments && static_cast<std::size_t>(limits.maxStates) >= size.spinStates)
                throw std::invalid_argument("The requested excited root is outside this CI spin sector.");
            const auto maximum = (std::min)(size.spinStates,
                static_cast<std::size_t>((std::numeric_limits<int>::max)()));
            const bool corrected = CorrectCAS(method, ci) && !tracking;
            const auto target = CASParentCount(method, ci, maximum, unlimited ? -1 : limits.maxStates);
            std::size_t count = unlimited ? 8 : static_cast<std::size_t>(limits.maxStates) + 1;
            // Read one guard eigenvalue to avoid cutting a degenerate group
            // at a finite window boundary. Never filter on a bare CAS energy.
            if (corrected) count = target + (target < maximum && limits.maxStates > 0);
            if (method == PostHFMethod::CASSCF) count = (std::max)(count, ci.weights.size());
            request.stateCount = unlimited && (corrected || !limits.cutoffEV)
                ? 0 : static_cast<int>((std::min)(count, maximum));
            for (;;) {
                CIResult result;
                if (method == PostHFMethod::FCI) result = CalculateFCI(hf, request);
                else if (method == PostHFMethod::CASCI) result = CalculateCASCI(hf, request);
                else {
                    CASSCFOptions options;
                    options.weights = ci.weights;
                    if (initial) options.initialOrbitals = *initial;
                    result = CalculateCASSCF(hf, request, options);
                }
                if (hf.terminate) throw std::runtime_error("CI calculation cancelled.");
                const auto& energies = result.totalHartree;
                if (!energies.size()) throw std::runtime_error("No CI states in the selected spin sector.");
                const auto found = static_cast<std::size_t>(energies.size());
                if (corrected) {
                    auto end = (std::min)(found, target);
                    if (limits.maxStates > 0) {
                        while (end < found && energies[end] - energies[end-1] < 1.e-8) ++end;
                        if (end == found && found < maximum && energies.size() == request.stateCount) {
                            request.stateCount = static_cast<int>((std::min)(maximum, 2 * found));
                            continue;
                        }
                    }
                    if (summary) {
                        *summary = {size, energies[0], result.spinSquared[0], result.workspaceEstimate};
                        summary->parentCount = end;
                        summary->limitedWindow = end < size.spinStates;
                    }
                    return result;
                }
                const auto positive = (energies.array() - energies[0] > 1.e-10).count();
                if (!request.stateCount || energies.size() < request.stateCount || found >= maximum ||
                    (!unlimited && positive >= limits.maxStates) ||
                    !limits.allows(0, energies[energies.size() - 1] - energies[0])) {
                    if (summary) *summary = {size, energies[0], result.spinSquared[0], result.workspaceEstimate};
                    return result;
                }
                request.stateCount = static_cast<int>((std::min)(maximum, 2 * found));
            }
        }

        // All ordering and filtering is separate from the CI result. In
        // particular the CASSCF objective and the HF snapshot remain intact.
        std::vector<std::size_t> energyOrder(const std::vector<CICorrection>& states)
        {
            if (states.empty() || states.front().parentColumn != 0)
                throw std::invalid_argument("Missing lower CAS correction.");
            std::vector<std::size_t> order(states.size());
            std::iota(order.begin(), order.end(), 0);
            for (std::size_t j = 0; j < states.size(); ++j) {
                if (!std::isfinite(states[j].totalHartree) ||
                    (j && states[j].parentColumn <= states[j-1].parentColumn))
                    throw std::invalid_argument("Invalid CAS corrections or parent order.");
                if (states[j].totalHartree < states[0].totalHartree - 1.e-10)
                    throw std::runtime_error("PT2 moved another root below the selected CAS parent. Review the active space.");
            }
            std::stable_sort(order.begin()+1, order.end(), [&](auto i, auto j) {
                return states[i].totalHartree < states[j].totalHartree;
            });
            return order;
        }

        void correct(HartreeFockAlgorithm& hf, PostHFMethod method, const CISettings& ci,
            const CIResult& result, CISummary& info, int tracked = 0)
        {
            auto o = ptOptions(ci, info.size.workspaceLimit);
            if (tracked) o.parentColumns = {0, tracked};
            else {
                o.parentColumns.resize(info.parentCount);
                std::iota(o.parentColumns.begin(), o.parentColumns.end(), 0);
            }
            const bool scf = method == PostHFMethod::CASSCF;
            auto states = CalculateMRPT2(hf, result, scf ? ParentMethod::CASSCF : ParentMethod::CASCI,
                scf ? ci.weights : std::vector<double>{}, o);
            for (const auto& s : states) {
                info.corrections.push_back({s.parentColumn, s.sectorRoot, 0,
                    s.parentHartree, s.correctionHartree, s.totalHartree, s.referenceWeight,
                    s.residual, s.retainedRank, s.rawColumns, s.intruder, s.closestDenominator});
                info.workspaceEstimate = (std::max)(info.workspaceEstimate, s.peakEstimatedBytes);
            }
            const auto order = energyOrder(info.corrections);
            for (std::size_t i = 0; i < order.size(); ++i)
                info.corrections[order[i]].correctedIndex = static_cast<int>(i);
            info.lowestHartree = info.corrections[0].totalHartree;
            CI::check(&hf.terminate);
        }

        double ciEnergy(HartreeFockAlgorithm& hf, PostHFMethod method, int root,
            const CISettings& ci, CIScanQuantity quantity, CISequencePoint* point)
        {
            if (CorrectCAS(method, ci)) {
                CISummary info;
                const bool ground = quantity == CIScanQuantity::GroundTotal;
                const auto parent = ciStates(hf, method, ci, {ground ? 0 : root, 0.}, false, &info);
                correct(hf, method, ci, parent, info);
                const auto& lower = info.corrections.front();
                for (auto j : energyOrder(info.corrections)) {
                    const auto& upper = info.corrections[j];
                    const double gap = upper.totalHartree - lower.totalHartree;
                    if (!ground && (gap <= 1.e-10 || --root != 0)) continue;
                    if (point) {
                        *point = {lower.parentHartree, upper.parentHartree, parent.spinSquared[0],
                            parent.spinSquared[j], {}, upper.parentColumn, 1., 1., 1.,
                            parent.gradientNorm, parent.residualNorm.maxCoeff(), lower, upper, info.limitedWindow};
                    }
                    return quantity == CIScanQuantity::Gap ? gap : upper.totalHartree;
                }
                throw std::runtime_error("No such positive corrected root in the CAS parent window.");
            }
            if (quantity == CIScanQuantity::GroundTotal)
                return ciStates(hf, method, ci, {}, false).totalHartree[0];
            const auto result = ciStates(hf, method, ci, {root, 0.}, false);
            const auto& energies = result.totalHartree;
            for (Eigen::Index i = 1; i < energies.size(); ++i) {
                const double gap = energies[i] - energies[0];
                if (gap > 1.e-10 && --root == 0)
                    return quantity == CIScanQuantity::Gap ? gap : energies[i];
            }
            throw std::runtime_error("The selected positive CI root is unavailable. Try a lower root.");
        }

        template<class HF>
        Spectral::ElectronicSpectrum spectrum(HF& hf, PostHFMethod method, Spectral::ExcitationLimits limits)
        {
            if (method == PostHFMethod::EOMCCSD || method == PostHFMethod::EOMCCSDTaStar)
                return EOMCCSD(hf).spectrum(limits, method == PostHFMethod::EOMCCSDTaStar);

            if constexpr (std::is_same_v<HF, RestrictedHartreeFock>) {
                RestrictedConfigurationIInteractionSingles cis(&hf);
                if (!cis.Init()) throw std::runtime_error("RHF CIS setup failed.");
                if (method == PostHFMethod::CIS) return cis.getSingletCISSpectrum(limits);
                if (method == PostHFMethod::CISD) return cis.getSingletCISDSpectrum(limits);
                if (method == PostHFMethod::TDHF) return cis.getSingletTDHFSpectrum(limits);
            } else {
                UnrestrictedConfigurationInteractionSingles cis(hf);
                if (method == PostHFMethod::CIS) return cis.getUCISSpectrum(nullptr, limits);
                if (method == PostHFMethod::CISD) return cis.getUCISDSpectrum(nullptr, limits);
                if (method == PostHFMethod::TDHF) return cis.getUTDHFSpectrum(limits);
            }
            throw std::invalid_argument("Unsupported excitation method.");
        }

        template<class HF>
        double scanEnergy(HF& hf, PostHFMethod method, int root)
        {
            const double ground = hf.GetTotalEnergy();
            switch (method) {
            case PostHFMethod::MP2:
                return ground + hf.CalculateMp2Energy();
            case PostHFMethod::CCSD:
            case PostHFMethod::CCSD_T: {
                SpinOrbitalCCSD cc(hf);
                const double energy = ground + cc.solve();
                return method == PostHFMethod::CCSD_T ? energy + cc.triplesCorrection() : energy;
            }
            case PostHFMethod::CIS:
            case PostHFMethod::TDHF: {
                auto lines = spectrum(hf, method, {root, 0.}).transitions;
                if (lines.size() != static_cast<size_t>(root))
                    throw std::runtime_error("Requested excitation root is unavailable. Try a lower root.");
                return lines.back().energy;
            }
            case PostHFMethod::CISD:
                if constexpr (std::is_same_v<HF, RestrictedHartreeFock>) {
                    RestrictedConfigurationIInteractionSingles cis(&hf);
                    if (!cis.Init()) throw std::runtime_error("RHF CIS setup failed.");
                    return cis.getSingletCISDEnergy(root);
                } else {
                    return UnrestrictedConfigurationInteractionSingles(hf).getUCISDEnergy(root);
                }
            case PostHFMethod::EOMCCSD:
            case PostHFMethod::EOMCCSDTaStar:
                return EOMCCSD(hf).excitationEnergy(root, method == PostHFMethod::EOMCCSDTaStar);
            default:
                throw std::invalid_argument("Unsupported post-HF method.");
            }
        }
    }

    Spectral::ElectronicSpectrum CorrectedCASLines(const Spectral::ElectronicSpectrum& parent,
        const std::vector<CICorrection>& corrections, Spectral::ExcitationLimits limits)
    {
        limits.validate();
        const auto order = energyOrder(corrections);
        auto spectrum = parent;
        spectrum.transitions.clear();
        std::vector<const Spectral::ElectronicTransition*> lines(order.size());
        for (const auto& line : parent.transitions)
            if (!line.lowerState && line.upperState < lines.size()) lines[line.upperState] = &line;
        for (auto j : order) {
            if (corrections[j].parentColumn != static_cast<int>(j))
                throw std::invalid_argument("Correct every candidate before sorting a CAS spectrum.");
            const double gap = corrections[j].totalHartree - corrections[0].totalHartree;
            if (gap <= 1.e-10) continue;
            if (!limits.allows(spectrum.transitions.size(), gap)) break;
            if (!lines[j]) throw std::runtime_error(
                "Missing CAS transition dipole. Check for a degenerate lower state.");
            auto line = *lines[j];
            line.energy = gap; // Electron populations and signed moments stay indexed by parent.
            spectrum.transitions.push_back(line);
        }
        return spectrum;
    }

    struct CISequence::Frame {
        Systems::Molecule geometry;
        CIResult pair;
        PostHFMethod method;
        CISettings settings;
        int root;
    };

    CISequence::CISequence() = default;
    CISequence::~CISequence() = default;

    double CISequence::Calculate(HartreeFockAlgorithm& hf, PostHFMethod method,
        int root, const CISettings& ci, CIScanQuantity quantity)
    {
        if (!IsCI(method) || root<1 || root>maxPostHFRoot ||
            (quantity!=CIScanQuantity::Gap && quantity!=CIScanQuantity::ExcitedTotal))
            throw std::invalid_argument("Overlap tracking requires a CI excited total or gap.");
        CI::check(&hf.terminate);
        const int requested = root;
        if (previous && (CorrectCAS(method, ci) || CorrectCAS(previous->method, previous->settings))) {
            const auto& last = previous->settings;
            if (previous->method != method || previous->root != root || last.twiceSpin != ci.twiceSpin ||
                last.correction != ci.correction || last.frozenInactive != ci.frozenInactive ||
                last.shift != ci.shift || last.shiftHartree != ci.shiftHartree ||
                last.inactive != ci.inactive || last.active != ci.active ||
                (method == PostHFMethod::CASSCF && (last.weights != ci.weights || last.frozen != ci.frozen)))
                throw std::invalid_argument("Start a new PT2 scan after changing the parent or correction settings.");
        }
        const auto* mol=hf.integralsRepository.getMolecule();
        if (!mol || !hf.converged) throw std::runtime_error("CI tracking requires converged HF.");
        Eigen::MatrixXd cross, initial;
        if (previous) {
            cross=CICrossOverlap(previous->geometry,*mol,&hf.terminate);
            // Frozen columns are defined by the current HF frame. Keep CASCI
            // fixed to the selected HF columns at every point as well.
            if (method==PostHFMethod::CASSCF && ci.frozen.empty())
                initial=TransportCIOrbitals(previous->pair.orbitalsAO,CI::startingOrbitals(hf,{}),cross);
        }
        CISummary summary;
        const int window=previous ? (std::max)(root,points.back().upperIndex) : root;
        auto current=ciStates(hf,method,ci,{window+2,0.},true,&summary,initial.size()?&initial:nullptr,true);
        const auto& energies=current.totalHartree;
        int upper=0;
        double overlap=1., active=1., inactive=1.;
        if (previous) {
            if (energies.size()<2) throw std::runtime_error("CI scan lost the excited state.");
            const auto match=MatchCIStates(previous->pair,current,cross,&hf.terminate,summary.size.workspaceLimit);
            upper=match.current[1];
            active=match.activeOverlap;
            inactive=match.inactiveOverlap;
            if (match.current[0]!=0 || match.ambiguous[0] || match.ambiguous[1] ||
                active<.5 || inactive<.5)
                throw std::runtime_error("Ambiguous CI scan assignment. Reduce the bond step or review the active orbitals.");
            overlap=(std::min)(std::abs(match.overlaps(0,0)),std::abs(match.overlaps(1,upper)));
            AlignCIPhases(current,match);
        } else {
            for (int j=1;j<energies.size();++j)
                if (energies[j]-energies[0]>1.e-10 && --root==0) { upper=j; break; }
        }
        if (!upper || energies[upper]-energies[0]<=1.e-10)
            throw std::runtime_error("The tracked positive CI excitation is unavailable.");
        const auto line=CITransition(hf,current,0,upper);
        const auto& mu=line.transitionDipole;
        CISequencePoint point{energies[0],energies[upper],current.spinSquared[0],current.spinSquared[upper],
            {mu.X,mu.Y,mu.Z},upper,overlap,active,inactive,current.gradientNorm,current.residualNorm.maxCoeff()};
        double gap=line.energy, total=energies[upper];
        if (CorrectCAS(method, ci)) {
            // Correct the matched pair, never the numerical indices from
            // the previous frame. Do not advance it on a failed solve.
            correct(hf, method, ci, current, summary, upper);
            point.lowerPT = summary.corrections[0];
            point.upperPT = summary.corrections[1];
            point.limitedWindow = summary.size.spinStates > 2;
            total = point.upperPT.totalHartree;
            gap = total - point.lowerPT.totalHartree;
            if (gap <= 1.e-10) throw std::runtime_error("The tracked PT2 gap became nonpositive.");
        }
        auto next=std::make_unique<Frame>();
        next->method=method;
        next->settings=ci;
        next->root=requested;
        next->geometry=*mol;
        next->pair.space=std::move(current.space);
        next->pair.orbitalsAO=std::move(current.orbitalsAO);
        next->pair.coefficients.resize(current.coefficients.rows(),2);
        next->pair.coefficients.col(0)=current.coefficients.col(0);
        next->pair.coefficients.col(1)=current.coefficients.col(upper);
        const auto& ss=current.spinSquared;
        next->pair.spinSquared=Eigen::Vector2d(ss[0],ss[upper]);
        CI::check(&hf.terminate);
        points.push_back(point);
        previous=std::move(next);
        return quantity==CIScanQuantity::Gap ? gap : total;
    }

    CISize PreviewCI(PostHFMethod method, const CISettings& settings, int orbitals, int nAlpha, int nBeta)
    {
        CISize size;
        ciRequest(method, settings, orbitals, nAlpha, nBeta, size);
        return size;
    }

    Spectral::ElectronicSpectrum PostHFSpectrum(HartreeFockAlgorithm& hf,
        PostHFMethod method, Spectral::ExcitationLimits limits, const CISettings& ci, CISummary* summary)
    {
        if (!IsExcitation(method) && !IsCI(method)) throw std::invalid_argument("Expected an excitation method.");
        limits.validate();
        if (IsCI(method)) {
            CISummary info;
            auto result = withReference(hf, [&](auto&) { return ciStates(hf, method, ci, limits, true, &info); });
            if (CorrectCAS(method, ci)) {
                correct(hf, method, ci, result, info);
                auto spectrum = CorrectedCASLines(result.spectrum, info.corrections, limits);
                if (summary) {
                    for (const auto& line : result.spectrum.transitions)
                        if (line.upperState < info.parentCount) info.parentTransitions.push_back(line);
                    *summary = std::move(info);
                }
                return spectrum;
            }
            if (summary) *summary = std::move(info);
            auto& lines = result.spectrum.transitions;
            std::size_t n = 0;
            while (n < lines.size() && limits.allows(n, lines[n].energy)) ++n;
            lines.resize(n);
            return std::move(result.spectrum);
        }
        return withReference(hf, [&](auto& ref) { return spectrum(ref, method, limits); });
    }

    double PostHFScanEnergy(HartreeFockAlgorithm& hf, PostHFMethod method, int root,
        const CISettings& ci, CIScanQuantity quantity, CISequencePoint* correctedPoint)
    {
        if (IsCI(method) && quantity != CIScanQuantity::GroundTotal &&
            quantity != CIScanQuantity::Gap && quantity != CIScanQuantity::ExcitedTotal)
            throw std::invalid_argument("Choose a valid CI scan quantity.");
        const bool excited = IsExcitation(method) || (IsCI(method) && quantity != CIScanQuantity::GroundTotal);
        if (excited && (root < 1 || root > maxPostHFRoot))
            throw std::invalid_argument("Choose an excitation root from 1 to 1024.");
        const double energy = withReference(hf, [&](auto& ref) {
            return IsCI(method) ? ciEnergy(hf, method, root, ci, quantity, correctedPoint) : scanEnergy(ref, method, root);
        });
        if (hf.terminate) throw std::runtime_error("Post-HF calculation cancelled");
        if (!std::isfinite(energy) || (IsExcitation(method) && energy <= 0.))
            throw std::runtime_error("Invalid post-HF energy. Check the HF reference and selected state.");
        return energy;
    }
}
