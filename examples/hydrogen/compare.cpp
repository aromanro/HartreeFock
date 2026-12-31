// Standalone client. The electronic and radial solvers receive no measured data.
#include "Constants.h"
#include "EnergySurface.h"
#include "FluorideRotor.h"
#include "PostHF.h"
#include "UnrestrictedHartreeFock.h"
#include "Vibrations.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace HartreeFock;

namespace {
const char* usage =
    "hartreefock_hydrogen H basis layers [--cartesian|--spherical] [--finite-mass]\n"
    "hartreefock_hydrogen HF basis method points T_K [--cartesian|--spherical] [--jobs n] [--save-curve path] [--finite-field] [--rotor|--coupled states]\n"
    "hartreefock_hydrogen HF basis saved curve.csv T_K [--rotor|--coupled states]";

int integer(const std::string& value)
{
    size_t read=0;
    const int n=std::stoi(value,&read);
    if(read!=value.size() || n<0) throw std::invalid_argument("Expected a nonnegative integer.");
    return n;
}

void hydrogen(const Chemistry::Basis& basis, int layers, bool spherical, bool finiteMass)
{
    if (layers > Chemistry::Basis::maxDiffuseLayers) throw std::invalid_argument("Use 0 to 4 diffuse layers");
    Systems::Molecule mol;
    mol.spherical = spherical;
    mol.alphaElectrons = 1;
    mol.betaElectrons = 0;
    const auto* h = basis.FindAtomByZ(1);
    if (!h) throw std::runtime_error("Need a hydrogen basis");
    mol.atoms.push_back(*h);
    if (layers && !Chemistry::Basis::AddDiffuseLayers(mol.atoms[0], layers))
        throw std::runtime_error("No eligible diffuse shells");
    mol.Init();
    UnrestrictedHartreeFock hf(3000);
    hf.addAsymmetry = false;
    hf.alpha = .5;
    hf.initGuess = 0.;
    hf.UseDIIS = true;
    hf.maxDIISiterations = 1000;
    hf.normalIterAfterDIIS = 0;
    hf.enforceAtomicSymmetry = true;
    hf.integralsRepository.SetUseLotsOfMemory(true);
    hf.Init(&mol);
    const double fixedGround = hf.Calculate();
    if (!hf.converged) throw std::runtime_error("UHF did not converge");
    // The electronic reference is clamped. Use the same reduced mass in
    // its contribution to each upper-state total as in the excitation gap.
    const double massU = finiteMass ? AtomicNuclearMassU(1) : 0.;
    const double mass = massU * ElectronMassesPerU;
    const double ground = finiteMass ? fixedGround * (mass / (1. + mass)) : fixedGround;
    if (finiteMass) std::cerr << std::setprecision(14) << "Hydrogen nuclear mass " << massU << " u, ";
    std::cerr << std::setprecision(14) << hf.numberOfOrbitals << " AOs, E = " << ground << " Eh\n";
    const auto spectrum = finiteMass ? OneElectronAtomicSpectrum(hf, PostHFMethod::CIS, {}, massU)
                                     : PostHFSpectrum(hf, PostHFMethod::CIS, {});
    // Keep the entire bright spectrum. Compare just the first five bound groups in the report.
    const auto& lines = spectrum.transitions;
    std::cout << "first_root,components,cm_inv,vacuum_nm,oscillator_strength,upper_total_Eh\n";
    for (size_t i = 0, end; i < lines.size(); i = end) {
        const auto& t = lines[i];
        double strength = 0.;
        for (end = i; end < lines.size() && std::abs(lines[end].energy - t.energy) <= 1.e-8; ++end)
            strength += lines[end].getOscillatorStrength();
        if (strength > 1.e-12)
            std::cout << t.upperState << ',' << end-i << ',' << t.getWavenumberCmInv() << ','
                      << t.getWavelengthNm() << ',' << strength << ',' << ground + t.energy << '\n';
    }
}

void fluoride(const Chemistry::Basis& basis, const std::string& method, const std::string& gridOrFile,
              double temperature, bool spherical, int jobs, const std::string& output, bool rotor,
              bool finiteField, std::optional<int> coupled)
{
    SurfaceSpec s;
    std::istringstream input("2\nhydrogen fluoride\nH 0 0 0\nF 0 0 1.73\n");
    s.molecule = ReadXYZ(input, basis, GeometryUnit::Bohr, 5, 5);
    s.molecule.spherical = spherical;
    s.allowReferenceDipole = !finiteField;
    if (finiteField) s.dipoleMethod = DipoleMethod::FiniteField;
    s.initialGuess = 0.;
    s.mixing = .5;
    s.addAsymmetry = false;
    s.maxIterations = 300;
    s.jobs = jobs;
    DiatomicCurve curve;
    if (method == "saved") {
        std::ifstream in(gridOrFile);
        std::string line;
        if (!std::getline(in, line)) throw std::runtime_error("Cannot read saved curve");
        if (line.ends_with('\r')) line.pop_back();
        if (line != "R_bohr,E_hartree,mu_au")
            throw std::runtime_error("Expected a curve with columns R_bohr,E_hartree,mu_au");
        std::vector<double> r, e, mu;
        while (std::getline(in, line)) {
            std::istringstream row(line);
            double x, y, z;
            char a,b;
            std::string extra;
            if (!(row >> x >> a >> y >> b >> z) || a!=',' || b!=',' || row >> extra)
                throw std::runtime_error("Invalid curve");
            r.push_back(x); e.push_back(y); mu.push_back(z);
            if (r.size()>maxRadialGridPoints) throw std::runtime_error("Too many curve points");
        }
        if (r.size() < 5) throw std::runtime_error("Curve is missing or too short");
        curve.radiiBohr = Eigen::Map<Eigen::VectorXd>(r.data(), r.size());
        curve.lowerHartree = Eigen::Map<Eigen::VectorXd>(e.data(), e.size());
        curve.permanentDipole = Eigen::Map<Eigen::VectorXd>(mu.data(), mu.size());
        const auto m = IsotopeMasses(s.molecule);
        curve.reducedMass = ElectronMassesPerU * (m[0]/m.sum()) * m[1];
    } else {
        if (method == "MP2") s.method = PostHFMethod::MP2;
        else if (method == "CCSD") s.method = PostHFMethod::CCSD;
        else if (method == "CCSD(T)") s.method = PostHFMethod::CCSD_T;
        else if (method != "RHF") throw std::runtime_error("Unknown method");
        const int count = integer(gridOrFile);
        if (count < 5 || count > maxRadialGridPoints) throw std::invalid_argument("Use 5 to 16386 grid points");
        std::cerr << s.molecule.CountNumberOfContractedGaussians() << " AOs, " << method << ", "
                  << count << " radial points\n";
        curve = ScanDiatomic(s, Eigen::VectorXd::LinSpaced(count, 1., 2.90));
        if (finiteField)
            std::cerr << "Max step change in dipole " << curve.field.maximumChange << " au\n";
        if (!output.empty()) {
            std::ofstream out(output);
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out << "R_bohr,E_hartree,mu_au\n" << std::setprecision(17);
            for (int i=0; i<count; ++i)
                out << curve.radiiBohr[i] << ',' << curve.lowerHartree[i] << ','
                    << curve.permanentDipole[i] << '\n';
            out.close();
        }
    }
    const auto v = SolveRadial(curve.radiiBohr, curve.lowerHartree, curve.reducedMass, 2);
    std::cerr << std::setprecision(14) << "J=0 spacing "
              << (v.energiesHartree[1] - v.energiesHartree[0])*Spectral::wavenumberPerHartree
              << " cm^-1\n";
    if (rotor) return fluorideRotor(curve,v,temperature);
    if (coupled) return fluorideCoupled(curve,v,temperature,*coupled);
    std::cout << "line,lower_J,upper_J,cm_inv,weight\n";
    for (const auto& t : RadialInfrared(curve, curve.reducedMass, 2, 1, 13, temperature))
        std::cout << (t.upperJ > t.lowerJ ? "R(" : "P(") << t.lowerJ << ")," << t.lowerJ << ','
                  << t.upperJ << ',' << t.energyHartree*Spectral::wavenumberPerHartree << ',' << t.weight << '\n';
}
}

int main(int argc, char** argv) try {
    std::cout << std::setprecision(15);
    if (argc < 4) throw std::invalid_argument(usage);
    const std::string target=argv[1];
    const bool atom=target=="H", saved=!atom && std::string(argv[3])=="saved";
    if (!atom && (target!="HF" || argc<6)) throw std::invalid_argument(usage);
    std::optional<bool> convention;
    std::optional<int> coupled;
    bool finiteMass=false, rotor=false, finiteField=false;
    std::string output;
    int jobs=1;
    for (int i=atom ? 4 : 6; i<argc; ++i) {
        const std::string option=argv[i];
        if (!atom && option=="--rotor" && !rotor && !coupled) rotor=true;
        else if (!atom && option=="--coupled" && !rotor && !coupled && i+1<argc) coupled=integer(argv[++i]);
        else if (saved) throw std::invalid_argument(usage);
        else if (!atom && option=="--finite-field" && !finiteField) finiteField=true;
        else if (option=="--cartesian" || option=="--spherical") {
            if (convention) throw std::invalid_argument("Specify one angular convention.");
            convention=option=="--spherical";
        } else if (atom && option=="--finite-mass" && !finiteMass) finiteMass=true;
        else if (!atom && option=="--jobs" && i+1<argc) jobs=integer(argv[++i]);
        else if (!atom && option=="--save-curve" && i+1<argc) output=argv[++i];
        else throw std::invalid_argument(usage);
    }
    Chemistry::Basis basis;
    basis.Load(argv[2]);
    const bool spherical=convention.value_or(basis.spherical);
    if (!saved) std::cerr << (spherical ? "Spherical" : "Cartesian") << " basis\n";
    if (atom) hydrogen(basis, integer(argv[3]), spherical, finiteMass);
    else {
        size_t read=0;
        const double temperature=std::stod(argv[5],&read);
        if (read!=std::string(argv[5]).size() || !std::isfinite(temperature) || temperature<=0.)
            throw std::invalid_argument("Expected a positive temperature in kelvin.");
        fluoride(basis, argv[3], argv[4], temperature, spherical, jobs, output, rotor, finiteField,coupled);
    }
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
