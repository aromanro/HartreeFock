// Sweep several requested root counts on the same converged reference.
#include "Basis.h"
#include "CISRoots.h"
#include "ElectronicSolverPolicy.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "UnrestrictedConfigurationInteractionSingles.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

namespace {
    using namespace HartreeFock;
    using Spectral::CISAlgorithm;
    using Spectral::ExcitationLimits;
    using Eigen::VectorXd;

    // Let the report query the compiled policy without duplicating thresholds.
    void printChoices()
    {
        using Block = ElectronicBlock;
        const std::map<std::string,Block> blocks = {
            {"cis",Block::Singlet}, {"triplet",Block::Triplet}, {"ucis",Block::UCIS},
            {"tdhf",Block::TDHF}, {"utdhf",Block::UTDHF},
            {"RHF",Block::RestrictedSeed}, {"UHF_cation",Block::UnrestrictedSeed}
        };
        std::string name;
        int n, k;
        while (std::cin >> name) {
            if (!(std::cin >> n >> k) || k <= 0 || k >= n)
                throw std::invalid_argument("Expected operator, dimension and partial root count");
            const auto block = blocks.at(name);
            std::cout << (automaticDavidson(block,n,k) ? "Davidson" : "Dense")
                      << ' ' << automaticDavidsonThreshold(block,k) << '\n';
        }
    }

    // Break the dimer degeneracy with a gradual change in bond length.
    // For the open-shell series add one H atom at the end of the chain.
    Systems::Molecule chain(int count, bool open, bool fluoride)
    {
        Chemistry::Basis basis;
        basis.Load(fluoride ? "HartreeFock/3-21g.1.nw" : "HartreeFock/sto3g.txt");
        if (!basis.FindAtomByZ(1) || (fluoride && !basis.FindAtomByZ(9)))
            throw std::runtime_error("Run from the repository root");
        auto h = *basis.FindAtomByZ(1);
        if (!fluoride) {
            h.shells.clear();
            h.AddShell("S");
            h.shells.back().AddGaussians(.65);
            h.shells.back().Normalize();
        }
        Systems::Molecule m;
        m.spherical = false;  // Match the recorded Cartesian calibration.
        auto add = [&](const auto& atom, double x, double y) {
            m.atoms.push_back(atom);
            m.atoms.back().SetPosition({x,y,0.});
        };
        const double spacing = fluoride ? 6. : 4.5;
        if (open) add(h,-spacing,0.);
        for (int i=0; i<count; ++i) {
            const double length = (fluoride ? 1.65 : 1.15) + .28*i/(count-1.);
            add(fluoride ? *basis.FindAtomByZ(9) : h, i*spacing, 0.);
            add(h, i*spacing, length);
        }
        m.betaElectrons = (fluoride ? 5 : 1)*count;
        m.alphaElectrons = m.betaElectrons + open;
        m.Init();
        return m;
    }

    VectorXd energies(const Spectral::ElectronicSpectrum& s, ExcitationLimits request)
    {
        if ((request.cisAlgorithm != CISAlgorithm::Automatic && s.cisAlgorithm != request.cisAlgorithm) ||
            s.cisAlgorithm == CISAlgorithm::Automatic || s.transitions.size() != size_t(request.maxStates))
            throw std::runtime_error("Unexpected solver or line count");
        VectorXd e(request.maxStates);
        for (int i=0; i<e.size(); ++i) e[i]=s.transitions[i].energy;
        return e;
    }

    VectorXd energies(const CISRoots& roots, ExcitationLimits request)
    {
        if ((request.cisAlgorithm != CISAlgorithm::Automatic && roots.algorithm != request.cisAlgorithm) ||
            roots.algorithm == CISAlgorithm::Automatic || roots.eigenvalues().size()-roots.first < request.maxStates)
            throw std::runtime_error("Unexpected solver or root count");
        return roots.eigenvalues().segment(roots.first,request.maxStates);
    }

    CISAlgorithm actual(const CISRoots& roots) { return roots.algorithm; }
    CISAlgorithm actual(const Spectral::ElectronicSpectrum& s) { return s.cisAlgorithm; }

    template<class HF> void prepare(HF& hf, Systems::Molecule& m)
    {
        hf.integralsRepository.SetUseLotsOfMemory(false);
        hf.alpha=.3;
        hf.initGuess=1.75;
        hf.normalIterAfterDIIS=0;
        hf.Init(&m);
        if (!std::isfinite(hf.Calculate()) || !hf.converged)
            throw std::runtime_error("SCF did not converge");
    }
}

int main(int argc,char** argv)
{
    try {
        if (argc==2 && std::string(argv[1])=="--policy") {
            printChoices();
            return 0;
        }
        if (argc<7) throw std::invalid_argument("Provide h2/hf, units, CPU, repeats, methods and root counts");
        const std::string system=argv[1], methods=argv[5];
        const int units=std::stoi(argv[2]), cpu=std::stoi(argv[3]), trials=std::stoi(argv[4]);
        const bool open=methods.starts_with("u");
        if ((system!="h2" && system!="hf") || units<2 || trials<1 || cpu<0 || cpu>=8*sizeof(DWORD_PTR) ||
            !SetThreadAffinityMask(GetCurrentThread(), DWORD_PTR(1)<<cpu))
            throw std::invalid_argument("Invalid system, trials or CPU");
        std::vector<int> counts;
        const bool verify=std::string(argv[argc-1])=="--auto";
        for (int i=6; i<argc-verify; ++i) counts.push_back(std::stoi(argv[i]));
        if (counts.empty() || !std::is_sorted(counts.begin(),counts.end()) || counts.front()<1)
            throw std::invalid_argument("Specify increasing positive counts");
        if (methods!="r" && methods!="u" && methods!="cis" && methods!="triplet" &&
            methods!="ucis" && methods!="tdhf" && methods!="utdhf")
            throw std::invalid_argument("Unknown electronic method");
        Eigen::setNbThreads(1);
        auto m=chain(units,open,system=="hf");
        const int n=m.CountNumberOfContractedGaussians();
        const int a=m.alphaElectrons, b=m.betaElectrons;
        const int dim=a*(n-a)+(open ? b*(n-b) : 0);
        if (counts.back()>=dim) throw std::invalid_argument("Choose a partial block");
        using Clock=std::chrono::steady_clock;
        auto sweep=[&](const std::string& kind,auto solve) {
            // Dense always diagonalizes the whole matrix. Use the same
            // full solve as reference for each shorter prefix in the trial.
            for (int trial=1; trial<=trials; ++trial) {
                CISAlgorithm used{};
                auto timed=[&](int k, CISAlgorithm algorithm) {
                    ExcitationLimits request{k,0.,algorithm};
                    const auto t=Clock::now();
                    VectorXd e;
                    {
                        const auto solution=solve(request);
                        used=actual(solution);
                        e=energies(solution,request);
                    }
                    const double ms=std::chrono::duration<double,std::milli>(Clock::now()-t).count();
                    if (!e.allFinite()) throw std::runtime_error("Non-finite energy");
                    return std::pair{e,ms};
                };
                const auto [ref,dense]=timed(counts.back(),CISAlgorithm::Dense);
                for (int k : counts) {
                    const auto [e,dl]=timed(k,verify ? CISAlgorithm::Automatic : CISAlgorithm::Davidson);
                    const double err=(e-ref.head(k)).cwiseAbs().maxCoeff();
                    if (err>1.e-8) throw std::runtime_error("Energy disagreement");
                    std::cout << system << ',' << units << ',' << kind << ',' << dim << ',' << k << ','
                              << trial << ',' << std::setprecision(9) << dense << ',' << dl << ',' << err
                              << ',' << cpu;
                    if (verify) std::cout << ',' << (used==CISAlgorithm::Dense ? "Dense" : "Davidson");
                    std::cout << std::endl;
                }
            }
        };
        if (open) {
            UnrestrictedHartreeFock hf;
            hf.addAsymmetry=false;
            prepare(hf,m);
            UnrestrictedConfigurationInteractionSingles ci(hf);
            if (methods=="u" || methods=="ucis") sweep("ucis",[&](auto r){return ci.unrestrictedRoots(r);});
            if (methods=="u" || methods=="utdhf") sweep("utdhf",[&](auto r){return ci.getUTDHFSpectrum(r);});
        } else {
            RestrictedHartreeFock hf;
            prepare(hf,m);
            RestrictedConfigurationIInteractionSingles ci(&hf);
            if (!ci.Init()) throw std::runtime_error("CIS initialization failed");
            if (methods=="r" || methods=="cis") sweep("cis",[&](auto r){return ci.singletRoots(r);});
            if (methods=="r" || methods=="triplet") sweep("triplet",[&](auto r){return ci.tripletRoots(r);});
            if (methods=="r" || methods=="tdhf") sweep("tdhf",[&](auto r){return ci.getSingletTDHFSpectrum(r);});
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
