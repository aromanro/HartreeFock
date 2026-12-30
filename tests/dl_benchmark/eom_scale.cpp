// Standalone x64 Release benchmark for the common EE-EOM-CCSD and
// EE-EOM-CCSD(T)(a)* CIS starting block. Run from the repository root.
#include "Basis.h"
#include "CCSpace.h"
#include "EOMCISGuess.h"
#include "EOMDavidson.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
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
    using Clock = std::chrono::steady_clock;

    Systems::Molecule molecule(const std::string& system, bool open)
    {
        Chemistry::Basis basis;
        basis.Load(system == "H2O" ? "HartreeFock/6-31++g_st__st_.1.nw" :
                   system == "H2O_small" ? "HartreeFock/6-31g.1.nw" :
                   system == "H2CO_diffuse" ? "HartreeFock/6-31+g_st_.1.nw" :
                   system == "H2CO" || system == "peroxide_dimer" ?
                   "HartreeFock/3-21g.1.nw" : "HartreeFock/6-31g_st_.1.nw");
        Systems::Molecule m;
        m.spherical = false;  // Match the recorded Cartesian calibration.
        int electrons = 0;
        auto atom = [&](unsigned z, double x, double y, double w) {
            const auto* a = basis.FindAtomByZ(z);
            if (!a) throw std::runtime_error("Missing atomic basis");
            m.atoms.push_back(*a);
            m.atoms.back().SetPosition({x/Bohr, y/Bohr, w/Bohr});
            electrons += z;
        };
        if (system.starts_with("H2O")) {
            const double a = 104.508 * std::acos(-1.) / 360.;
            const double x = .95784 * std::cos(a), y = .95784 * std::sin(a);
            atom(1,x,y,0.); atom(8,0.,0.,0.); atom(1,x,-y,0.);
        } else if (system.starts_with("H2CO")) {
            atom(6,0.,0.,0.); atom(8,1.21,0.,0.);
            atom(1,-.58,.93,0.); atom(1,-.58,-.93,0.);
        } else if (system == "CO2") {
            atom(8,-1.16,0.,0.); atom(6,0.,0.,0.); atom(8,1.16,0.,0.);
        } else if (system == "peroxide_dimer") {
            for (double d : {0.,1.}) {
                const double x=.31*d, y=4.*d, z=.19*d;
                atom(8,x-.738,y,z); atom(8,x+.738,y,z);
                atom(1,x-.89,y+.96,z); atom(1,x+.89,y-.34,z+.897);
            }
        } else throw std::invalid_argument("Unknown molecule");
        m.alphaElectrons = electrons/2;
        m.betaElectrons = electrons/2-open;
        m.Init();
        return m;
    }

    template<class HF>
    void run(const std::string& name, HF& hf, bool open, int repeats)
    {
        auto m = molecule(name,open);
        hf.integralsRepository.SetUseLotsOfMemory(false);
        hf.alpha = .3;
        hf.initGuess = 1.75;
        hf.normalIterAfterDIIS = 0;
        hf.Init(&m);
        if (!std::isfinite(hf.Calculate()) || !hf.converged) throw std::runtime_error("SCF failed");
        const EOM::Space space(hf);
        const int n = space.restricted ? space.singles/2 : space.singles;
        const Eigen::Index sector = space.restricted ? n+Eigen::Index(n)*(n+1)/2 : space.size();
        for (int roots : {1,2,3,5,10}) {
            if (EOM::usesDenseSolver(sector,roots) || double(sector)*roots>8.e6)
                throw std::runtime_error("Production EOM would bypass this seed");
            for (int trial=1; trial<=repeats; ++trial) {
                Eigen::VectorXd dense, dl;
                double denseMs=0., dlMs=0.;
                int products=0;
                for (int side : {0,1}) {
                    const bool iterative = (trial+side)%2==0;
                    const auto method = iterative ? CISAlgorithm::Davidson : CISAlgorithm::Dense;
                    const auto start = Clock::now();
                    const auto states = EOM::cisGuesses(space, roots, method);
                    const double ms = std::chrono::duration<double,std::milli>(Clock::now()-start).count();
                    if ((states.products>0)!=iterative || states.energies.size()!=roots ||
                        !states.energies.allFinite() || states.vectors.cols()!=roots)
                        throw std::runtime_error("Invalid CIS seed results or algorithm fallback");
                    if (iterative) { dl=states.energies; dlMs=ms; products=states.products; }
                    else { dense=states.energies; denseMs=ms; }
                }
                const double err = (dense-dl).cwiseAbs().maxCoeff();
                if (err>1.e-8) throw std::runtime_error("CIS seeds disagree");
                std::cout << name << ',' << (open?"UHF_cation":"RHF") << ',' << hf.numberOfOrbitals
                          << ',' << n << ',' << roots << ',' << trial << ',' << denseMs << ',' << dlMs
                          << ',' << products << ',' << err << std::endl;
            }
        }
    }
}

int main(int argc, char** argv)
{
    try {
        const int cpu = argc>3 ? std::stoi(argv[3]) : 0;
        if (cpu<0 || cpu>=8*sizeof(DWORD_PTR) ||
            !SetThreadAffinityMask(GetCurrentThread(), DWORD_PTR(1)<<cpu))
            throw std::runtime_error("Choose an available logical processor");
        Eigen::setNbThreads(1);
        const int repeats = argc>1 ? std::stoi(argv[1]) : 5;
        if (repeats<1) throw std::invalid_argument("Positive repeat count required");
        std::cout << std::setprecision(10)
                  << "system,reference,orbitals,dimension,roots,trial,dense_ms,dl_ms,products,max_error_ha" << std::endl;
        bool matched=false;
        for (const std::string system : {"H2O_small","H2O_polarized","H2CO","H2O",
                                         "H2CO_polarized","H2CO_diffuse","CO2","peroxide_dimer"}) {
            if (argc>2 && std::string(argv[2])!="all" && system!=argv[2]) continue;
            matched=true;
            RestrictedHartreeFock rhf;
            run(system,rhf,false,repeats);
            UnrestrictedHartreeFock uhf;
            uhf.addAsymmetry=false;
            run(system,uhf,true,repeats);
        }
        if(!matched) throw std::invalid_argument("Unknown EOM fixture");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
