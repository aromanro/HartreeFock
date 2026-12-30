// One process per observation. Run from the repository root.
#include "Basis.h"
#include "CISGeometry.h"
#include "CISInitialGuess.h"
#include "CISRoots.h"
#include "Relativity.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "UnrestrictedConfigurationInteractionSingles.h"
#include "VibrationalSolverPolicy.h"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>

namespace bench {
    using Spectral::CISAlgorithm;
    using Clock = std::chrono::steady_clock;
    using Milliseconds = std::chrono::duration<double, std::milli>;
    Clock::time_point start;
    double setupMs, elapsedMs;
    PROCESS_MEMORY_COUNTERS_EX before{}, after{};
    CISAlgorithm requested;
    // The recorded electronic dimensions use Cartesian shells, even for
    // augmented basis files whose header requests pure harmonics.
    bool spherical = false;

    void memory(PROCESS_MEMORY_COUNTERS_EX& counters)
    {
        if (!GetProcessMemoryInfo(GetCurrentProcess(), reinterpret_cast<PROCESS_MEMORY_COUNTERS*>(&counters),
                                  sizeof(counters)))
            throw std::runtime_error("Cannot read Windows memory counters");
    }

    template<class F> auto measure(F solve)
    {
        memory(before);
        const auto t = Clock::now();
        auto output = solve();
        const auto end = Clock::now();
        memory(after);
        setupMs = Milliseconds(t-start).count();
        elapsedMs = Milliseconds(end-t).count();
        return output;
    }

    void result(int dimension, CISAlgorithm actual, const Eigen::VectorXd& energies)
    {
        if (actual == CISAlgorithm::Automatic || (actual != requested && requested != CISAlgorithm::Automatic))
            throw std::runtime_error("Algorithm fallback in measured call");
        if (energies.size() == 0 || !energies.allFinite()) throw std::runtime_error("No finite spectrum");
        std::cout << std::setprecision(17) << "{";
        if (requested == CISAlgorithm::Automatic)
            std::cout << "\"actual\":\"" << (actual == CISAlgorithm::Dense ? "Dense" : "Davidson") << "\",";
        std::cout << "\"dimension\":" << dimension << ",\"setup_ms\":" << setupMs
                  << ",\"solve_ms\":" << elapsedMs << ",\"before_ws\":" << before.WorkingSetSize
                  << ",\"setup_peak_ws\":" << before.PeakWorkingSetSize
                  << ",\"peak_ws\":" << after.PeakWorkingSetSize
                  << ",\"setup_peak_commit\":" << before.PeakPagefileUsage
                  << ",\"peak_commit\":" << after.PeakPagefileUsage << ",\"energies\":[";
        for (Eigen::Index i=0; i<energies.size(); ++i)
            std::cout << (i ? "," : "") << energies[i];
        std::cout << "]}\n";
    }

    Systems::Molecule water(int size, double bond = .95784)
    {
        const std::vector<std::string> files{"sto3g.txt", "6-31++g_st__st_.1.nw",
                                           "aug-cc-pvdz.1.nw", "d-aug-cc-pvdz.0.nw"};
        Chemistry::Basis basis;
        basis.Load("HartreeFock/" + files.at(size));
        if (!basis.Supports(1,8)) throw std::runtime_error("Missing water basis");
        const auto h = *basis.FindAtomByZ(1);
        Systems::Molecule m;
        m.spherical = spherical;
        m.atoms = {h, *basis.FindAtomByZ(8), h};
        const double a = 104.508 * std::acos(-1.) / 360.;
        const double x = bond * std::cos(a) / Bohr, y = bond * std::sin(a) / Bohr;
        m.atoms[0].SetPosition({x, y, 0.});
        m.atoms[2].SetPosition({x,-y, 0.});
        m.alphaElectrons = m.betaElectrons = 5;
        m.Init();
        return m;
    }

    Systems::Molecule carbonDioxide()
    {
        Chemistry::Basis basis;
        basis.Load("HartreeFock/6-31g_st_.1.nw");
        if (!basis.Supports(6,8)) throw std::runtime_error("Missing CO2 basis");
        const auto o = *basis.FindAtomByZ(8);
        Systems::Molecule m;
        m.spherical = spherical;
        m.atoms = {o, *basis.FindAtomByZ(6), o};
        m.atoms[0].SetPosition({-1.16/Bohr, 0., 0.});
        m.atoms[2].SetPosition({ 1.16/Bohr, 0., 0.});
        m.alphaElectrons = m.betaElectrons = 11;
        m.Init();
        return m;
    }

    template<class HF> void prepare(HF& hf, Systems::Molecule& m)
    {
        hf.integralsRepository.SetUseLotsOfMemory(false);
        hf.alpha = .3;
        hf.initGuess = 1.75;
        hf.normalIterAfterDIIS = 0;
        hf.Init(&m);
        if (!std::isfinite(hf.Calculate()) || !hf.converged)
            throw std::runtime_error("Reference did not converge");
    }
}

#include "vibrational.h"
#include "seeds.h"

namespace bench {
    using namespace HartreeFock;

    // Let the calibration report use the preview and the actual dispatch
    // functions without maintaining a separate table of switch points.
    bool vibrationalCase(const std::string& kind)
    {
        return kind == "vci" || kind == "vci4" || kind == "vci6" || kind == "vci8" ||
            kind == "dvr" || kind == "ir" || kind == "fit" || kind == "symmetric" || kind == "heavy";
    }

    void vibrationalPolicy()
    {
        std::string kind;
        int n, k;
        while (std::cin >> kind) {
            if (!vibrationalCase(kind) || !(std::cin >> n >> k) || k <= 0 || k >= n)
                throw std::invalid_argument("Expected vibrational method, dimension and partial level count");
            const bool vci=kind.starts_with("vci"), probe=kind=="ir";
            const int threshold = vci ? automaticVCIThreshold(k) : automaticRadialThreshold(k,probe);
            const auto solver = vci ? selectVCIAlgorithm(n,k,CISAlgorithm::Automatic) :
                                      selectRadialAlgorithm(n,k,CISAlgorithm::Automatic,probe);
            std::cout << (solver == CISAlgorithm::Davidson ? "Davidson" : "Dense") << ' ' << threshold << '\n';
        }
    }

    void lines(int n, int roots, const Spectral::ElectronicSpectrum& s)
    {
        if (s.transitions.size() != size_t(roots)) throw std::runtime_error("Unexpected line count");
        Eigen::VectorXd e(roots);
        for (int i=0; i<roots; ++i) e[i] = s.transitions[i].energy;
        result(n, s.cisAlgorithm, e);
    }

    template<class HF> void guesses(const HF& hf, int n, int roots)
    {
        std::vector<CISGuessRequest> requests;
        for (int i=1; i<=roots; ++i) requests.push_back({i, {}});
        const auto block = measure([&] { return MakeCISInitialGuesses(hf, requests, requested); });
        Eigen::VectorXd e(roots);
        for (int i=0; i<roots; ++i) {
            if (block.at(i).cisAlgorithm != requested) throw std::runtime_error("Seed fallback");
            e[i] = block[i].energyHartree;
        }
        result(n, block.front().cisAlgorithm, e);
    }

    void electronic(const std::string& kind, int size, int roots)
    {
        auto m = size == 4 ? carbonDioxide() : water(size);
        const Spectral::ExcitationLimits limits{roots, 0., requested};
        if (kind.starts_with("u")) {
            // Doublet water cation, spin-conserving excitations.
            --m.betaElectrons;
            m.Init();
            UnrestrictedHartreeFock hf;
            hf.addAsymmetry = false;
            prepare(hf,m);
            UnrestrictedConfigurationInteractionSingles cis(hf);
            const int n = int(cis.getExcitations().size());
            if (kind == "uguess") guesses(hf,n,roots);
            else if (kind == "utdhf") lines(n, roots, measure([&]{return cis.getUTDHFSpectrum(limits);}));
            else if (kind == "ucis") lines(n, roots, measure([&]{return cis.getUCISSpectrum(nullptr,limits);}));
            else if (kind == "ucisd") lines(n, roots, measure([&]{return cis.getUCISDSpectrum(nullptr,limits);}));
            else throw std::invalid_argument("Unknown UHF case");
            return;
        }
        RestrictedHartreeFock hf;
        prepare(hf,m);
        const int occupied = hf.nrOccupiedLevels;
        const int n = occupied*(hf.numberOfOrbitals-occupied);
        if (kind == "geometry" || kind == "track") {
            std::optional<CISGeometry> previous;
            if (kind == "track") {
                auto old = water(size, .95484);
                RestrictedHartreeFock anchor;
                prepare(anchor,old);
                previous = EvaluateCISGeometry(anchor,roots,nullptr,CISAlgorithm::Dense);
            }
            const auto state = measure([&]{
                return EvaluateCISGeometry(hf,roots,previous ? &*previous : nullptr,requested);
            });
            result(n,state.cisAlgorithm,Eigen::VectorXd::Constant(1,state.gapHartree));
        } else if (kind == "guess") {
            guesses(hf,n,roots);
        } else if (kind == "soc") {
            SpinOrbitOptions options;
            options.cisAlgorithm = requested;
            options.cisRootsPerSpin = roots;
            const auto mixed = measure([&]{return CalculateCISSpinOrbit(hf,options);});
            if (mixed.tripletAlgorithm != requested) throw std::runtime_error("Triplet fallback");
            result(n, mixed.singletAlgorithm, mixed.excitationHartree);
        } else {
            RestrictedConfigurationIInteractionSingles cis(&hf);
            if (!cis.Init()) throw std::runtime_error("CIS initialization failed");
            if (kind == "triplet") {
                const auto block = measure([&]{return cis.tripletRoots(limits);});
                result(n, block.algorithm, block.eigenvalues().head(roots));
            } else if (kind == "tdhf") lines(n,roots,measure([&]{return cis.getSingletTDHFSpectrum(limits);}));
            else if (kind == "cis") lines(n,roots,measure([&]{return cis.getSingletCISSpectrum(limits);}));
            else if (kind == "cisd") lines(n,roots,measure([&]{return cis.getSingletCISDSpectrum(limits);}));
            else throw std::invalid_argument("Unknown RHF case");
        }
    }
}

int main(int argc, char** argv)
{
    using namespace bench;
    try {
        if (argc == 2 && std::string(argv[1]) == "--vibrational-policy") {
            vibrationalPolicy();
            return 0;
        }
        if (argc == 6 && std::string(argv[5]) == "--spherical") spherical = true;
        else if (argc != 5) throw std::invalid_argument("Expected method, size, roots, dense|dl|auto [--spherical]");
        const std::string kind(argv[1]), solver(argv[4]);
        const int size = std::stoi(argv[2]), roots = std::stoi(argv[3]);
        const bool vibration = vibrationalCase(kind);
        if (vibration && spherical)
            throw std::invalid_argument("Angular basis selection applies only to electronic calculations");
        if (roots <= 0 || (solver != "dense" && solver != "dl" && !(vibration && solver=="auto")))
            throw std::invalid_argument("Invalid request");
        requested = solver == "dl" ? CISAlgorithm::Davidson :
                    solver == "auto" ? CISAlgorithm::Automatic : CISAlgorithm::Dense;
        Eigen::setNbThreads(1);
        // Keep both algorithms on the same logical processor on hybrid CPUs.
        DWORD_PTR allowed, system;
        if (!GetProcessAffinityMask(GetCurrentProcess(), &allowed, &system) || !allowed)
            throw std::runtime_error("Cannot read the allowed CPU set");
        const DWORD_PTR preferred = DWORD_PTR(1) << 4;
        const DWORD_PTR cpu = allowed & preferred ? preferred : allowed & (~allowed + 1);
        if (!SetThreadAffinityMask(GetCurrentThread(), cpu))
            throw std::runtime_error("Cannot pin the benchmark thread");
        start = Clock::now();
        if (vibration) vibrational(kind,size,roots,requested);
        else if (kind == "eom") seeds(kind,size,roots,requested);
        else electronic(kind,size,roots);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
