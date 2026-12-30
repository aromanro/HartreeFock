// Collision partner for CO2 in nitrogen. Only the equilibrium C-O distance
// is read from the saved spherical MP2 field. No observed spectrum is used.
#include "Quadrupole.h"
#include "DirectTDHF.h"
#include <numbers>

namespace {
using namespace HartreeFock;

Eigen::VectorXd coordinates(double r) {
    Eigen::VectorXd x=Eigen::VectorXd::Zero(6);
    x[2]=-.5*r;
    x[5]=.5*r;
    return x;
}

struct Minimum {
    double r,energy,gradient,curvature;
};

Minimum optimize(const SurfaceSpec& s,double reducedMass) {
    // Five-point derivatives in bond length. As for CO2, the displacement
    // step in mass-weighted coordinates is 1.5 atomic units.
    const double h=1.5/std::sqrt(reducedMass);
    double r=2.;
    for(int it=0;it<10;++it) {
        std::array<double,5> e;
        RunSurfaceJobs(5,e.size(),SurfaceJobBytes(s),"N2 minimum",{},nullptr,
            [&](std::size_t k,const std::atomic_bool* stop) {
                e[k]=EvaluateSurface(s,coordinates(r+(int(k)-2)*h),nullptr,stop).totalHartree;
            });
        const double g=(e[0]-e[4]+8*(e[3]-e[1]))/(12*h);
        const double c=(16*(e[1]+e[3])-30*e[2]-e[0]-e[4])/(12*h*h);
        std::cerr<<"N2  R "<<std::setprecision(12)<<r*Bohr<<" A   E "<<e[2]<<"   gradient "<<g<<'\n';
        if(!(c>0.)) throw std::runtime_error("Unstable N2 stretch.");
        if(std::abs(g)<1.e-7) return {r,e[2],g,c};
        r-=g/c;
    }
    throw std::runtime_error("N2 MP2 geometry did not converge.");
}

void reference(RestrictedHartreeFock& hf,Systems::Molecule& m,
               const Eigen::MatrixXd* q=nullptr,double field=0.) {
    hf.UseDIIS=true;
    hf.normalIterAfterDIIS=0;
    hf.alpha=.5;
    hf.initGuess=.75;
    hf.useOrthonormalBasis=!q;
    hf.integralsRepository.SetUseLotsOfMemory(true);
    hf.Init(&m);
    if(q) hf.h-=field*(*q);
    if(!std::isfinite(hf.CalculateStable()) || !hf.converged)
        throw std::runtime_error("RHF failed to converge.");
}

struct Quadrupole {
    double rhf,mp2,inner;
};

Quadrupole quadrupole(const SurfaceSpec& s,double r) {
    // Same operator, normalization and finite fields as Quadrupole.h.
    // The two nitrogen nuclei contribute 2 * 7 * (r/2)^2.
    const auto m=MoleculeAt(s,coordinates(r));
    const auto q=co2::axialOperator(m);
    constexpr double h=1.e-5;
    constexpr int steps[]={-2,-1,1,2};
    std::array<double,4> energy,rhf;
    RunSurfaceJobs(4,4,SurfaceJobBytes(s),"N2 quadrupole",{},nullptr,
        [&](std::size_t k,const std::atomic_bool*) {
            auto molecule=m;
            const double field=h*steps[k];
            RestrictedHartreeFock hf(500);
            reference(hf,molecule,&q,field);
            rhf[k]=hf.GetTotalEnergy()+field*3.5*r*r;
            energy[k]=rhf[k]+hf.CalculateMp2Energy();
        });
    const auto response=[&](const auto& e) { return ((e[0]-e[3])+8*(e[2]-e[1]))/(12*h); };
    const Quadrupole result{response(rhf),response(energy),(energy[2]-energy[1])/(2*h)};
    if(!(std::abs(result.mp2-result.inner)<1.e-5))
        throw std::runtime_error("N2 quadrupole step check failed.");
    return result;
}

struct Response {
    Spectral::DirectTDHF direct;
    Spectral::ElectronicSpectrum spectrum;
};

Response response(Systems::Molecule molecule) {
    // Return the two compact representations so each molecule's large
    // electronic-integral workspace is released before solving the next.
    RestrictedHartreeFock hf(500);
    reference(hf,molecule);
    Response result{Spectral::DirectTDHF(hf),PostHFSpectrum(hf,PostHFMethod::TDHF,{})};
    const auto occ=hf.nrOccupiedLevels;
    if(result.spectrum.transitions.size()!=occ*(hf.numberOfOrbitals-occ))
        throw std::runtime_error("Incomplete singlet TDHF spectrum.");
    return result;
}

double alpha(const Response& m,double u=0.) {
    return m.direct.evaluate(0.,u).isotropic().real();
}

// Isotropic electronic Casimir-Polder integral, (3/pi) integral over
// alpha_CO2(iu) * alpha_N2(iu) du. Substitute u=tan(theta).
double dispersion(const Response& a,const Response& b,int count) {
    double sum=0.;
    for(int i=0;i<count;++i) {
        const double u=std::tan((i+.5)*std::numbers::pi/(2.*count));
        sum+=alpha(a,u)*alpha(b,u)*(1.+u*u);
    }
    return 1.5*sum/count;
}

double stateSum(const Response& a,const Response& b) {
    // Integrate each pair of singlet oscillator strengths analytically.
    double sum=0.;
    for(const auto& i:a.spectrum.transitions) for(const auto& j:b.spectrum.transitions)
        sum+=1.5*i.getOscillatorStrength()*j.getOscillatorStrength()/
             (i.energy*j.energy*(i.energy+j.energy));
    return sum;
}
}

int main(int argc,char** argv) try {
    if(argc!=4)
        throw std::invalid_argument("Usage: hartreefock_co2_n2 basis.nw spherical-mp2.field output.csv");
    const auto grid=co2::loadGrid(argv[2],false);
    if(grid.basis!="spherical "+std::filesystem::path(argv[1]).filename().string())
        throw std::invalid_argument("Expected the spherical CO2 field for this basis.");
    Chemistry::Basis basis;
    basis.Load(argv[1]);
    SurfaceSpec s;
    std::istringstream input("2\nN2\nN 0 0 -1\nN 0 0 1\n");
    s.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr);
    s.molecule.spherical=true;
    s.method=PostHFMethod::MP2;
    s.maxIterations=500;
    s.mixing=.5;
    const double massU=IsotopeMasses(s.molecule)[0]; // 14N
    const double reducedMass=.5*massU*ElectronMassesPerU;
    const auto eq=optimize(s,reducedMass);
    const double B=Spectral::wavenumberPerHartree/(2.*reducedMass*eq.r*eq.r);
    const auto q=quadrupole(s,eq.r);
    std::cerr<<"N2  B "<<B<<" cm^-1   Q "<<q.mp2<<" ea0^2\n";

    co2::CO2 carbon(basis,true);
    carbon.radius=grid.radius;
    const auto n=response(MoleculeAt(s,coordinates(eq.r)));
    const auto c=response(MoleculeAt(carbon.s,carbon.position(0,0,0)));
    const double coarse=dispersion(c,n,256),fine=dispersion(c,n,512),sum=stateSum(c,n);
    if(!(fine>0. && std::abs(coarse-fine)<1.e-8*fine && std::abs(sum-fine)<1.e-8*fine))
        throw std::runtime_error("TDHF dispersion quadrature and singlet state sums disagree.");
    std::cerr<<"CO2-N2  C6 "<<fine<<" Eh a0^6\n";

    std::ofstream out(argv[3]);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<"N_mass_u,NN_bohr,NN_A,N2_mp2_Eh,dE_dR_au,d2E_dR2_au,N2_Be_cm_inv,"
         "N2_rhf_Q_au,N2_mp2_Q_au,N2_mp2_Q_inner_au,CO_bohr,N2_alpha_au,CO2_alpha_au,"
         "N2_singlet_states,CO2_singlet_states,CO2_N2_C6_au,C6_256_au,C6_state_sum_au\n"
       <<std::setprecision(17)<<massU<<','<<eq.r<<','<<eq.r*Bohr<<','<<eq.energy<<','
       <<eq.gradient<<','<<eq.curvature<<','<<B<<','<<q.rhf<<','<<q.mp2<<','<<q.inner<<','
       <<grid.radius<<','<<alpha(n)<<','<<alpha(c)<<','<<n.spectrum.transitions.size()<<','
       <<c.spectrum.transitions.size()<<','<<fine<<','<<coarse<<','<<sum<<'\n';
    out.close();
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
