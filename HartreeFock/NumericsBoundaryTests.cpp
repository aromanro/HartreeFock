// Regression for Eigen allocations crossing the numerical-library boundary.
#include "Basis.h"
#include "ChemUtils.h"
#include "Constants.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include "RestrictedCCSD.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "ElectronicSpectrum.h"
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <type_traits>



namespace {
// The molecular energy tolerances are too loose to detect a stale conversion.
static_assert(Hartree == 27.211386245981 && Bohr == 0.529177210544, "CODATA 2022 energy and length");
static_assert(DebyePerAtomicUnit > 2.54174647146 && DebyePerAtomicUnit < 2.54174647148, "Dipole conversion");

Systems::Molecule neutralAtom(const Chemistry::Basis& basis, unsigned int z)
{
    Systems::Molecule mol;
    for (const auto& atom : basis.atoms)
        if (atom.Z == z) { mol.atoms.push_back(atom); break; }
    if (mol.atoms.empty()) throw std::runtime_error("Atomic test basis missing");
    const auto [a, b] = Chemistry::ChemUtils::GetGroundStateElectronsForZ(z);
    mol.alphaElectrons = a;
    mol.betaElectrons = b;
    mol.Init();
    return mol;
}

// Evaluate the atomic determinant energy without using DIIS orbital energies.
double directEnergy(const HartreeFock::HartreeFockAlgorithm& hf,
                    const Eigen::MatrixXd& pa, const Eigen::MatrixXd& pb)
{
    const Eigen::MatrixXd p = pa + pb;
    double e = (p * hf.h).trace();
    const auto& eri = hf.integralsRepository;
    const int n = hf.numberOfOrbitals;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                for (int l = 0; l < n; ++l)
                    e += 0.5 * (p(i,j) * p(k,l) * eri.getElectronElectron(i,j,k,l)
                        - (pa(i,j) * pa(k,l) + pb(i,j) * pb(k,l)) * eri.getElectronElectron(i,l,k,j));
    return e;
}

void checkAtomicScf(const Chemistry::Basis& basis)
{
    HartreeFock::UnrestrictedHartreeFock u;
    u.addAsymmetry = false;
    u.alpha = 0.3;
    u.initGuess = 1.75;
    u.normalIterAfterDIIS = 0;
    // Reuse a solver across atoms with different orbital counts, as in a scan.
    for (unsigned int z : {6u, 1u, 8u}) {
        auto mol = neutralAtom(basis, z);
        u.Init(&mol);
        const double e = u.CalculateWithOptionalMp2(false);
        const double direct = directEnergy(u, u.DensityMatrixPlus, u.DensityMatrixMinus);
        if (!u.converged || !u.UseDIIS || !(std::abs(e - direct) < 1e-9))
            throw std::runtime_error("UHF DIIS energy differs from the final determinant");
        const double expected = z == 6 ? -37.198392564 : z == 8 ? -73.804150233 : -0.46658184956;
        if (!(std::abs(e - expected) < 1e-7))
            throw std::runtime_error("Incorrect atomic STO-3G ground-state energy");
    }

    auto closed = neutralAtom(basis, 10);
    HartreeFock::RestrictedHartreeFock r;
    r.alpha = 0.3;
    r.initGuess = 1.75;
    r.normalIterAfterDIIS = 0;
    r.Init(&closed);
    const double e = r.Calculate();
    const Eigen::MatrixXd spin = 0.5 * r.DensityMatrix;
    if (!r.converged || !(std::abs(e - directEnergy(r, spin, spin)) < 1e-9))
        throw std::runtime_error("RHF DIIS energy differs from the final determinant");
}

Systems::Molecule diatomic(const Chemistry::Basis& basis, unsigned int z1, unsigned int z2)
{
    Systems::Molecule mol;
    for (unsigned int z : {z1, z2})
        for (const auto& atom : basis.atoms)
            if (atom.Z == z) { mol.atoms.push_back(atom); break; }
    if (mol.atoms.size() != 2) throw std::runtime_error("Diatomic test basis missing");
    mol.alphaElectrons = mol.betaElectrons = (z1 + z2) / 2;
    mol.Init();
    return mol;
}

struct UnrestrictedProbe : HartreeFock::UnrestrictedHartreeFock
{
    using HartreeFock::UnrestrictedHartreeFock::startFromDensity;
};

// Carrying the converged density along a scan must reach stretched geometries where the initial guess fails.
void checkDensityReuse(const Chemistry::Basis& basis)
{
    auto place = [](Systems::Molecule& mol, double angstroms) {
        mol.atoms[1].SetPosition(Vector3D<double>(angstroms / Bohr, 0., 0.));
    };

    auto hydrogenFluoride = diatomic(basis, 1, 9);
    HartreeFock::RestrictedHartreeFock r;
    r.alpha = 0.3;
    r.initGuess = 1.75;
    r.normalIterAfterDIIS = 0;
    r.reuseDensity = true;
    double e = 0.;
    for (double distance : {0.9, 1.4, 1.9, 2.4, 2.9}) {
        place(hydrogenFluoride, distance);
        r.Init(&hydrogenFluoride);
        e = r.Calculate();
        const Eigen::MatrixXd spin = 0.5 * r.DensityMatrix;
        const double direct = directEnergy(r, spin, spin) + hydrogenFluoride.NuclearRepulsionEnergy();
        if (!r.converged || !(std::abs(e - direct) < 1e-8))
            throw std::runtime_error("Stretched HF molecule did not converge from the previous density");
    }
    // Reference from a fine scan which had 0.03 angstrom between the points.
    if (!(std::abs(e + 98.122949474) < 1e-7))
        throw std::runtime_error("Incorrect stretched HF molecule energy");

    // A different basis size must fall back to the initial guess.
    auto hydrogen = diatomic(basis, 1, 1);
    place(hydrogen, 0.7);
    r.Init(&hydrogen);
    if (!(std::abs(r.Calculate() + 1.117349035) < 1e-7) || !r.converged)
        throw std::runtime_error("A density for another molecule was reused");

    // Starting from the symmetric solution, the spin symmetry still has to break when the bond is stretched.
    // The steps are small on purpose, bigger ones might break it by accident.
    UnrestrictedProbe u;
    u.alpha = 0.3;
    u.initGuess = 1.75;
    u.normalIterAfterDIIS = 0;
    u.addAsymmetry = true;
    u.reuseDensity = true;
    for (double distance : {0.7, 0.9, 1.1, 1.3, 1.5, 1.7}) {
        place(hydrogen, distance);
        u.Init(&hydrogen);
        e = u.Calculate();
        if (!u.converged) throw std::runtime_error("UHF H2 scan did not converge");
    }
    if (!(std::abs(e + 0.945042229) < 1e-7))
        throw std::runtime_error("UHF H2 scan kept the spin symmetric solution");

    // The symmetry is broken now, so the density is used.
    place(hydrogen, 1.9);
    u.Init(&hydrogen);
    if (!u.startFromDensity || !(std::abs(u.Calculate() + 0.938948134) < 1e-7) || !u.converged)
        throw std::runtime_error("UHF H2 did not continue from the previous density");

    // Same basis size, but one electron less.
    place(hydrogen, 0.7);
    hydrogen.betaElectrons = 0;
    u.Init(&hydrogen);
    if (u.startFromDensity)
        throw std::runtime_error("A density with another electron count was reused");
    if (!(std::abs(u.Calculate() + 0.521885562) < 1e-7) || !u.converged)
        throw std::runtime_error("Incorrect H2+ energy after a scan");
}

void checkPostHF(Systems::Molecule& molecule)
{
    struct Probe : HartreeFock::RestrictedHartreeFock {
        using RestrictedHartreeFock::RestrictedHartreeFock;
        bool cancel = false;
        bool stale = false;
        int physicalSteps = 0;
        int mp2Calls = 0;
        double Step(int iter) override {
            const double change = RestrictedHartreeFock::Step(iter);
            // Model a stale DIIS energy even when the occupied space is stable.
            if (stale && UseDIIS) totalEnergy -= 1.;
            if (!UseDIIS) ++physicalSteps;
            if (cancel) terminate = true;
            return change;
        }
        double CalculateMp2Energy() override {
            ++mp2Calls;
            return RestrictedHartreeFock::CalculateMp2Energy();
        }
    };

    Probe probe;
    probe.Init(&molecule);
    probe.cancel = true;
    probe.CalculateWithOptionalMp2(true);
    if (probe.converged || probe.mp2Calls) throw std::runtime_error("MP2 ran after cancellation");

    Probe exhausted(1);
    exhausted.Init(&molecule);
    bool rejected = false;
    try { exhausted.CalculateWithOptionalMp2(true); }
    catch (const std::runtime_error&) { rejected = true; }
    if (!rejected || exhausted.mp2Calls) throw std::runtime_error("MP2 accepted an unconverged reference");

    for (int extra : {0, 1, 3}) {
        Probe stale;
        stale.Init(&molecule);
        stale.stale = true;
        stale.normalIterAfterDIIS = extra;
        const double e = stale.Calculate();
        if (!stale.converged || !stale.UseDIIS || stale.physicalSteps < 2 ||
            stale.physicalSteps < extra || !(std::abs(e + 1.11671432506) < 1e-7))
            throw std::runtime_error("SCF accepted a stale DIIS energy without reconverging");
    }

    probe.terminate = false;
    probe.cancel = false;
    probe.normalIterAfterDIIS = 0;
    probe.Init(&molecule);
    const double e = probe.CalculateWithOptionalMp2(true);
    if (!probe.converged || probe.mp2Calls != 1 || !(std::abs(e + 1.129872196) < 1e-7))
        throw std::runtime_error("HF plus MP2 energy incorrect after restart");

    probe.VisitMp2Amplitudes([&](int,int,int,int,double) { probe.terminate = true; });
    if (!probe.terminate || probe.GetMP2Energy() != 0.)
        throw std::runtime_error("RHF kept a cancelled MP2 correction");
    probe.terminate = false;
    probe.eigenvals(1) = probe.eigenvals(0);
    try { probe.CalculateMp2Energy(); }
    catch (const std::runtime_error&) { return; }
    throw std::runtime_error("RHF accepted a zero MP2 denominator");
}


void checkSpectrum()
{
    using namespace Spectral;
    using Shape = ElectronicSpectrum::LineShape;

    auto near = [](double actual, double expected,
        const char* name)
        {
            if (!(std::abs(actual - expected) <
                1e-10 * (1. + std::abs(expected))))
                throw std::runtime_error(name);
        };

    ElectronicTransition t;

    t.energy = 0.15;
    t.transitionDipole = Vector3D<double>(1., 0., 2.);

    ElectronicSpectrum s;

    s.transitions.push_back(t);
    s.populations = { 0.8, 0.2 };

    near(t.getEnergyEV(), 4.08170793689715, "eV");
    near(t.getWavelengthNm(), 303.75568352753, "Wavelength");
    near(t.getWavenumberCmInv(), 32921.194704471, "Wavenumber");

    near(t.getOscillatorStrength(), 0.5, "Oscillator strength");
    near(t.getEinsteinA(), 361462631.0625, "Einstein A");

    near(s.getAbsorptionWeight(t), 0.4, "Absorption weight");
    near(s.getPhotonRate(t), 72292526.2125, "Photon rate");
    near(s.getEmittedPowerHartreePerSecond(t),
        10843878.931875, "Power");

    s.fwhmHartree = 0.01;

    for (auto shape : { Shape::Gaussian, Shape::Lorentzian })
    {
        s.lineShape = shape;

        const double peak = shape == Shape::Gaussian
            ? 37.577491147986 : 25.464790894703;

        near(s.getAbsorptionDensity(0.150), peak, "Peak");

        near(s.getAbsorptionDensity(0.145),
            peak / 2., "Left half height");

        near(s.getAbsorptionDensity(0.155),
            peak / 2., "Right half height");
    }
}

}

int main(int argc, char** argv)
{
    try {
        std::cout << std::unitbuf << "Eigen alignment=" << EIGEN_DEFAULT_ALIGN_BYTES
            << ", system allocator=" << EIGEN_MALLOC_ALREADY_ALIGNED << '\n';
        // Client allocates; library destructor frees. The old AVX2/SSE mix
        // crashed here with STATUS_HEAP_CORRUPTION in x64 Release.
        for (int n=1; n<=32; ++n) {
            auto hf=std::make_unique<HartreeFock::RestrictedHartreeFock>();
            hf->h=Eigen::MatrixXd::Ones(n,n);
        }
        Chemistry::Basis basis; basis.Load(argc>1 ? argv[1] : "sto3g.txt");
        Systems::Molecule molecule;
        for (const auto& atom : basis.atoms) if (atom.Z==1) {
            molecule.atoms={atom,atom}; break;
        }
        if (molecule.atoms.size()!=2) throw std::runtime_error("Hydrogen basis not found");
        molecule.atoms[1].SetPosition(Vector3D<double>(0.,0.,1.4));
        molecule.alphaElectrons=molecule.betaElectrons=1;
        molecule.Init();
        checkSpectrum();
        checkAtomicScf(basis);
        checkDensityReuse(basis);
        checkPostHF(molecule);
        auto run=[&](auto& hf) {
            hf.Init(&molecule);
            const double energy=hf.Calculate();
            const double mp2=hf.CalculateMp2Energy();
            if (!hf.converged || std::abs(energy+1.11671432506)>1E-7 || !std::isfinite(mp2))
                throw std::runtime_error("H2 HF/MP2 calculation failed");
            std::cout << "HF=" << energy << ", MP2=" << mp2 << '\n';
        };
        HartreeFock::RestrictedHartreeFock rhf; 
        run(rhf);
        
        Spectral::ElectronicSpectrum spectrum;

        spectrum.reference =
            Spectral::ElectronicSpectrum::captureReference(rhf);

        const auto& ref = spectrum.reference;

        if (ref.type != Spectral::SpectrumReference::Type::RHF ||
            ref.occupiedAlpha != std::vector<bool>{true, false} ||
            ref.occupiedBeta != ref.occupiedAlpha ||
            ref.geometry.size() != 2 ||
            ref.geometry[1].positionBohr.Z != 1.4 ||
            ref.energyHartree != rhf.GetTotalEnergy())
        {
            throw std::runtime_error("Incorrect H2 spectrum reference");
        }

        const double originalMP2 = rhf.GetMP2Energy(); 
        int amplitudes = 0;
        
        const double visitedMP2=rhf.VisitMp2Amplitudes([&](int,int,int,int,double t){
            if(!std::isfinite(t))throw std::runtime_error("Non-finite exposed MP2 amplitude");++amplitudes;});
        if(!amplitudes || std::abs(visitedMP2-originalMP2)>1e-12)
            throw std::runtime_error("Shared MP2 amplitude visitor changed the RHF energy");
        HartreeFock::RestrictedConfigurationIInteractionSingles cis(&rhf);
        static_assert(!std::is_copy_constructible_v<decltype(cis)>);
        static_assert(!std::is_copy_assignable_v<decltype(cis)>);
        if (!cis.Init() || !cis.getSpinOrbitalCISMatrix().allFinite())
            throw std::runtime_error("CIS boundary test failed");
        const Eigen::MatrixXd before = cis.getSpinOrbitalCISMatrix();
        if (!cis.Init() || !before.isApprox(cis.getSpinOrbitalCISMatrix()))
            throw std::runtime_error("CIS reinitialization changed the reference matrix");
        // Library allocates; client frees the matrix buffer.
        rhf.C.resize(0,0); rhf.h.resize(0,0);
        HartreeFock::UnrestrictedHartreeFock uhf; run(uhf);
        if (std::abs(uhf.GetMP2Energy()-originalMP2)>1e-9)
            throw std::runtime_error("UMP2 does not recover the RHF MP2 limit");
        uhf.Cplus.resize(0,0); uhf.Cminus.resize(0,0);
        // Independent ordered spin-orbital MP2 sum, using direct AO contraction
        // rather than the cached transform and unique-pair production loops.
        auto checkOpenShell=[&](int z,int na,int nb) {
            Systems::Molecule open;
            for (const auto& atom:basis.atoms) if(atom.Z==z) {open.atoms={atom};break;}
            if(open.atoms.empty()) throw std::runtime_error("Open-shell basis missing");
            if(z==1) {
                const auto hydrogen=open.atoms.front();open.atoms.assign(5,hydrogen);
                for(int k=0;k<5;++k) open.atoms[k].SetPosition(Vector3D<double>(.12*k*k,.17*(k%2),1.6*k));
            }
            open.alphaElectrons=na;open.betaElectrons=nb;open.Init();
            HartreeFock::UnrestrictedHartreeFock u;u.UseDIIS=true;u.Init(&open);u.Calculate();
            if(!u.converged) throw std::runtime_error("Open-shell HF failed");
            const int n=u.numberOfOrbitals;
            std::vector<int> occ,vir;
            auto eps=[&](int p){return p%2?u.eigenvalsplus(p/2):u.eigenvalsminus(p/2);};
            for(int p=0;p<2*n;++p) ((p/2<(p%2?na:nb))?occ:vir).push_back(p);
            auto coulomb=[&](int p,int a,int q,int b) {
                if(p%2!=a%2 || q%2!=b%2) return 0.;
                const auto& c=p%2?u.Cplus:u.Cminus;
                const auto& d=q%2?u.Cplus:u.Cminus;
                double g=0.;
                for(int mu=0;mu<n;++mu) for(int nu=0;nu<n;++nu)
                    for(int la=0;la<n;++la) for(int si=0;si<n;++si)
                        g+=c(mu,p/2)*c(nu,a/2)*d(la,q/2)*d(si,b/2)
                            *u.integralsRepository.getElectronElectron(mu,nu,la,si);
                return g;
            };
            double reference=0.;
            for(int i:occ) for(int j:occ) for(int a:vir) for(int b:vir) {
                const double g=coulomb(i,a,j,b)-coulomb(i,b,j,a);
                reference+=.25*g*g/(eps(i)+eps(j)-eps(a)-eps(b));
            }
            const double actual=u.CalculateMp2Energy();
            if(std::abs(actual-reference)>1e-10) throw std::runtime_error("UMP2 differs from direct AO spin-orbital reference");
            double emitted[3]={};
            u.VisitMp2Amplitudes([&](bool up,bool tau,int i,int j,int a,int b,double t){
                const double den=(up?u.eigenvalsplus:u.eigenvalsminus)(i)
                    +(tau?u.eigenvalsplus:u.eigenvalsminus)(j)
                    -(up?u.eigenvalsplus:u.eigenvalsminus)(a)
                    -(tau?u.eigenvalsplus:u.eigenvalsminus)(b);
                emitted[up==tau?(up?0:1):2]+=t*t*den;
            });
            if(std::abs(emitted[0]+emitted[1]+emitted[2]-reference)>1e-10)
                throw std::runtime_error("UMP2 amplitude/energy inconsistency");
            if(z==1 && !(emitted[0]<-1e-8 && emitted[1]<-1e-8 && emitted[2]<-1e-8))
                throw std::runtime_error("H5 fixture must exercise all UMP2 spin channels");
            std::swap(u.Cplus,u.Cminus);std::swap(u.eigenvalsplus,u.eigenvalsminus);
            std::swap(u.occupiedPlus,u.occupiedMinus);
            if(std::abs(u.CalculateMp2Energy()-reference)>1e-10)
                throw std::runtime_error("UMP2 spin-swap invariance failed");
            int calls = 0;
            u.VisitMp2Amplitudes([&](bool,bool,int,int,int,int,double) { ++calls; u.terminate = true; });
            if (calls != 1 || u.GetMP2Energy() != 0.)
                throw std::runtime_error("UMP2 failed to stop after cancellation");
            std::cout<<"UMP2 Z="<<z<<" direct="<<reference<<" aa="<<emitted[0]
                <<" bb="<<emitted[1]<<" ab="<<emitted[2]<<'\n';
        };
        checkOpenShell(3,2,1);checkOpenShell(5,3,2);checkOpenShell(1,3,2);
        molecule.alphaElectrons=1;molecule.betaElectrons=0;molecule.Init();
        HartreeFock::UnrestrictedHartreeFock one;one.Init(&molecule);one.Calculate();
        int emitted=0;
        if(!one.converged || one.VisitMp2Amplitudes([&](bool,bool,int,int,int,int,double){++emitted;})!=0. || emitted)
            throw std::runtime_error("One-electron UMP2 must vanish");

        const auto ion = Spectral::ElectronicSpectrum::captureReference(one);

        if (ion.type != Spectral::SpectrumReference::Type::UHF ||
            ion.occupiedAlpha != std::vector<bool>{true, false} ||
            ion.occupiedBeta != std::vector<bool>{false, false})
        {
            throw std::runtime_error("Incorrect H2+ spectrum reference");
        }

        molecule.alphaElectrons=molecule.betaElectrons=1;molecule.Init();
        HartreeFock::RestrictedCCSD cc; run(cc); cc.InitCC();
        const double ccMP2=cc.MP2EnergyFromt4();
        if (!std::isfinite(ccMP2) || std::abs(ccMP2-cc.CalculateMp2Energy())>1E-8)
            throw std::runtime_error("CCSD initial-amplitude boundary test failed");

        // Verify GaussianOrbital::getGradient and getLaplacian (including axial/nodal points where R components are 0)
        {
            const Vector3D<double> center(0.3, -0.5, 0.7);
            const std::vector<Vector3D<double>> testPts = {
                center,                                    // exact origin (R = 0)
                center + Vector3D<double>(0.8, 0.0, 0.0),  // Lebedev axial point (R.Y = R.Z = 0)
                center + Vector3D<double>(0.0, -0.6, 0.0), // Lebedev axial point (R.X = R.Z = 0)
                center + Vector3D<double>(0.0, 0.0, 1.1),  // Lebedev axial point (R.X = R.Y = 0)
                center + Vector3D<double>(0.4, -0.3, 0.0), // nodal plane (R.Z = 0)
                center + Vector3D<double>(0.4, -0.3, 0.5)  // general 3D point
            };
            const double h = 1e-5;
            for (unsigned int L = 0; L <= 3; ++L) {
                for (unsigned int l = 0; l <= L; ++l) {
                    for (unsigned int m = 0; m <= L - l; ++m) {
                        const unsigned int n = L - l - m;
                        Orbitals::GaussianOrbital g;
                        g.center = center;
                        g.alpha = 1.35;
                        g.coefficient = 0.75;
                        g.angularMomentum = Orbitals::QuantumNumbers::QuantumNumbers(l, m, n);
                        g.Normalize();

                        for (const auto& pt : testPts) {
                            const Vector3D<double> grad = g.getGradient(pt);
                            const double lap = g.getLaplacian(pt);
                            if (!std::isfinite(grad.X) || !std::isfinite(grad.Y) || !std::isfinite(grad.Z) || !std::isfinite(lap))
                                throw std::runtime_error("Non-finite GaussianOrbital gradient or Laplacian");

                            const double gx = (g(pt + Vector3D<double>(h, 0, 0)) - g(pt - Vector3D<double>(h, 0, 0))) / (2. * h);
                            const double gy = (g(pt + Vector3D<double>(0, h, 0)) - g(pt - Vector3D<double>(0, h, 0))) / (2. * h);
                            const double gz = (g(pt + Vector3D<double>(0, 0, h)) - g(pt - Vector3D<double>(0, 0, h))) / (2. * h);
                            const double g0 = g(pt);
                            const double lapFD = (
                                g(pt + Vector3D<double>(h, 0, 0)) + g(pt - Vector3D<double>(h, 0, 0)) +
                                g(pt + Vector3D<double>(0, h, 0)) + g(pt - Vector3D<double>(0, h, 0)) +
                                g(pt + Vector3D<double>(0, 0, h)) + g(pt - Vector3D<double>(0, 0, h)) - 6. * g0) / (h * h);

                            const double gradErr = std::max({ std::abs(grad.X - gx), std::abs(grad.Y - gy), std::abs(grad.Z - gz) });
                            const double lapErr = std::abs(lap - lapFD);
                            if (!std::isfinite(gx) || !std::isfinite(gy) || !std::isfinite(gz) ||
                                !std::isfinite(lapFD) || gradErr > 1e-7 || lapErr > 1e-5)
                                throw std::runtime_error("GaussianOrbital gradient/Laplacian FD mismatch");
                        }
                    }
                }
            }
        }

        // Verify Hund's-rule atomic ground-state (alpha, beta) electron counts in ChemUtils
        {
            for (unsigned int Z = 1; Z <= 57; ++Z) {
                const unsigned int unpaired = Chemistry::ChemUtils::GetUnpairedElectronsForZ(Z);
                const auto [a, b] = Chemistry::ChemUtils::GetGroundStateElectronsForZ(Z);
                if (a + b != Z || a < b || a - b != unpaired)
                    throw std::runtime_error("ChemUtils ground-state electron parity/count mismatch");
            }
            auto expectAB = [](unsigned int Z, unsigned int expA, unsigned int expB) {
                const auto [a, b] = Chemistry::ChemUtils::GetGroundStateElectronsForZ(Z);
                if (a != expA || b != expB)
                    throw std::runtime_error("ChemUtils Hund's-rule occupation mismatch for Z=" + std::to_string(Z));
            };
            expectAB(1, 1, 0);   // H
            expectAB(2, 1, 1);   // He
            expectAB(6, 4, 2);   // C (^3P)
            expectAB(7, 5, 2);   // N (^4S)
            expectAB(8, 5, 3);   // O (^3P)
            expectAB(10, 5, 5);  // Ne
            expectAB(24, 15, 9); // Cr (3d5 4s1, ^7S)
            expectAB(29, 15, 14);// Cu (3d10 4s1, ^2S)
            expectAB(46, 23, 23);// Pd (4d10, ^1S)
            for (unsigned int invalid : {0u, 58u, 64u}) {
                try {
                    Chemistry::ChemUtils::GetGroundStateElectronsForZ(invalid);
                    throw std::runtime_error("Unsupported atomic spin guessed from parity");
                } catch (const std::out_of_range&) {}
            }
        }

        std::cout << "Allocation, RHF/UHF, MP2, CIS, CCSD, ChemUtils, Spectral, and GaussianOrbital derivative tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n'; return 1;
    }
}
