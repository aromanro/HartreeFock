// Gas-phase 12C16O2. The same four-mode vibrational models as the GUI.
#include "Constants.h"
#include "CO2Field.h"
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

using namespace HartreeFock;

void report(const NormalModes& m,const AnharmonicField& field,const std::string& prefix) {
    // The one-quantum rows correspond to bend x, bend y,
    // symmetric stretch and asymmetric stretch.
    for(int k=0;k<4;++k)
        std::cout<<prefix<<"harmonic,"<<k+1<<','<<m.frequenciesCm[k]<<','<<m.intensitiesKmPerMol[k]<<','
            <<(k<2)<<','<<(k==2)<<','<<(k==3)<<','<<(k==0?"1000":k==1?"0100":k==2?"0010":"0001")<<",1\n";
    for(int cutoff:{4,6,7,8}) {
        AnharmonicOptions o;
        o.basisQuanta=cutoff;
        o.maxQuanta=3;
        const auto label=cutoff==4 ? std::string("VPT2") : "VCI"+std::to_string(cutoff);
        if(cutoff!=4) o.method=AnharmonicMethod::VCI;
        const auto spectrum=AnharmonicInfrared(field,o);
        const auto& c=spectrum.coefficients;
        std::cerr<<label<<" missing resonances "<<spectrum.boundaryResonances<<" max ratio "
            <<spectrum.maxMixingRatio<<" boundary "<<spectrum.maxBoundaryWeight<<'\n';
        for(int i=1;i<c.cols();++i) {
            const auto& level=spectrum.levels[i];
            const double wn=level.energyCm-spectrum.levels[0].energyCm;
            if(wn>4100.) break;
            double intensity=0.;
            for(const auto& t:spectrum.lines) if(!t.lower && t.upper==i) intensity=t.weight*IRKmPerMolFactor;
            std::cout<<prefix<<label<<','<<i<<','<<wn<<','<<intensity<<','<<c.col(i).segment<2>(1).squaredNorm()
                <<','<<c(3,i)*c(3,i)<<','<<c(4,i)*c(4,i)<<',';
            for(int q:level.quanta) std::cout<<q;
            std::cout<<','<<level.character<<'\n';
        }
        std::cout.flush();
    }
}

// Attach rigid-rotor structure to supplied vibrational band origins and
// integrated weights. The first band is perpendicular, the others parallel.
// The two equivalent components of the bend have already been summed.
void contour(double radiusAngstrom) {
    const double r=radiusAngstrom/Bohr;
    const double B=Spectral::wavenumberPerHartree/(4.*15.99491461957*ElectronMassesPerU*r*r);
    NormalModes m;
    m.rotor=Rotor::Linear;
    m.rotationalCm<<0,B,B;
    m.frequenciesCm.resize(1);
    m.intensities.resize(1);
    std::cout<<"band,lower_J,upper_J,cm_inv,km_mol\n";
    double wn,area;
    int band=0;
    while(std::cin>>wn>>area) {
        // Principal axis 0 is the bond. RotationalBands infers the symmetry
        // from the direction of the displacement and projects the dipole.
        const int axis=band==0?1:0;
        m.modes=Eigen::VectorXd::Unit(9,axis);
        m.frequenciesCm[0]=wn;
        m.intensities[0]=area/IRKmPerMolFactor;
        m.dipoleDerivatives=Eigen::Vector3d::Unit(axis)*std::sqrt(m.intensities[0]);
        double sum=0.;
        // Preserve the published angular-only Cartesian reference.
        for(const auto& line:RotationalBands(m,296.,nullptr,1.,0.,IRIntensityUnit::KmPerMol,
                {},LinearPolarization::Displacement,RotationalWeight::Angular)) {
            if(line.lowerJ%2 || (axis==0 && line.lowerJ==line.upperJ))
                throw std::runtime_error("Forbidden branch");
            sum+=line.weight;
            std::cout<<band<<','<<line.lowerJ<<','<<line.upperJ<<','<<line.wavenumberCm<<','<<line.weight<<'\n';
        }
        if(std::abs(sum-area)>1.e-8*area) throw std::runtime_error("Band area mismatch");
        ++band;
    }
    if(band!=4) throw std::runtime_error("Expected four CO2 bands");
}

int main(int argc,char** argv) try {
    if(argc==3 && std::string(argv[1])=="--lines") {
        std::cout<<std::setprecision(14);
        contour(std::stod(argv[2]));
        return 0;
    }
    if(argc!=6 || (std::string(argv[5])!="--cartesian" && std::string(argv[5])!="--spherical"))
        throw std::invalid_argument("Usage: hartreefock_co2_baseline basis RHF|MP2 symmetry|general|extrapolate step --cartesian|--spherical");
    const bool spherical=std::string(argv[5])=="--spherical";
    const bool mp2=std::string(argv[2])=="MP2";
    if(!mp2 && std::string(argv[2])!="RHF") throw std::invalid_argument("Unknown method");
    const std::string grid=argv[3];
    size_t read=0;
    const double h=std::stod(argv[4],&read);
    if(read!=std::string(argv[4]).size() || !(h>0.) || !std::isfinite(h))
        throw std::invalid_argument("Positive step required");
    const auto start=std::chrono::steady_clock::now();
    const auto elapsed=[&]{return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
    std::cout<<std::setprecision(12);
    std::cerr<<std::setprecision(13);
    Chemistry::Basis basis;
    basis.Load(argv[1]);
    if(!basis.Supports(6,8)) throw std::invalid_argument("A basis for carbon and oxygen is required");
    const char* convention=spherical ? "Spherical" : "Cartesian";
    std::cerr<<convention<<" shells\n";
    std::cout<<"electronic,angular_basis,r_A,grid,solver,level,cm_inv,km_mol,bend_weight,sym_weight,asym_weight,quanta,character\n";
    const auto prefix=[&](double r,const char* step) {
        std::ostringstream data;
        data<<argv[2]<<','<<convention<<','<<std::setprecision(13)<<r<<','<<step<<',';
        return data.str();
    };
    if(grid=="symmetry") {
        // Use the same linear molecule, finite differences and dipoles as
        // the current study. The original force fields used unseeded SCF.
        co2::CO2 model(basis,spherical);
        if(!mp2) model.s.method.reset();
        model.jobs=4;
        model.optimize(nullptr,false);
        const auto coarse=model.sample(h),fine=model.sample(.5*h);
        const auto field=model.field(fine);
        report(model.m,field,prefix(model.radius*Bohr,"half"));
        const auto extrapolated=model.field(co2::CO2::extrapolate(coarse,fine));
        report(model.m,extrapolated,prefix(model.radius*Bohr,"extrapolated"));
        return 0;
    }
    if(grid!="general" && grid!="extrapolate") throw std::invalid_argument("Unknown displacement grid");
    const bool fine=grid=="extrapolate";
    std::istringstream input("3\nCO2\nO 0 0 -1.16\nC 0 0 0\nO 0 0 1.16\n");
    SurfaceSpec s;
    s.molecule=ReadXYZ(input,basis,GeometryUnit::Angstrom);
    s.molecule.spherical=spherical;
    s.molecule.Init();
    s.seedFromAnchor=true;
    s.mixing=.5;
    s.maxIterations=300;
    if(mp2) {
        s.method=PostHFMethod::MP2;
        s.dipoleMethod=DipoleMethod::RelaxedMP2;
    }
    OptimizationOptions opt;
    opt.gradient=mp2 ? DerivativeMethod::Numerical : DerivativeMethod::Analytical;
    opt.extrapolate=fine;
    opt.progress=[&](const OptimizationStep& step) {
        std::cerr<<elapsed()<<" s  E "<<step.totalHartree<<"  gradient "<<step.maxGradient<<'\n';
    };
    std::cerr<<s.molecule.CountNumberOfContractedGaussians()<<" functions\n";
    auto fit=OptimizeGeometry(s,opt);
    if(!fit.converged) throw std::runtime_error(fit.diagnostic);
    const auto geometry=MoleculeAt(s,fit.point);
    const auto& x=fit.point.coordinates;
    const double distance=Bohr*(x.segment<3>(3)-x.head<3>()).norm();
    std::cerr<<elapsed()<<" s  O-C "<<distance<<" A\n";
    DerivativeRequest r;
    r.gradient=r.hessian=r.dipoleJacobian=opt.gradient;
    r.extrapolate=fine;
    auto eq=Differentiate(s,fit.point,r);
    const auto m=AnalyzeVibrations(geometry,eq.hessian,eq.dipoleJacobian);
    std::cerr<<elapsed()<<" s  B "<<m.rotationalCm.transpose()<<"  frequencies "<<m.frequenciesCm.transpose()
        <<"\nkm/mol "<<m.intensitiesKmPerMol.transpose()<<"\n";
    if(m.rotor!=Rotor::Linear || m.frequenciesCm.size()!=4 || m.marginal || m.imaginary ||
       m.borderlineLinear || std::abs(m.frequenciesCm[1]-m.frequenciesCm[0])>.1 ||
       m.intensitiesKmPerMol[2]>.01) throw std::runtime_error("Check CO2 geometry and assignments.");
    ForceFieldOptions f;
    f.step=h;
    f.extrapolate=fine;
    auto field=BuildAnharmonicField(s,eq,m,f);
    std::cerr<<elapsed()<<" s  displacements "<<field.evaluations<<"  overlap "<<field.minOverlap
        <<"  h to h/2 changes "<<field.cubicChangeCm<<"  "<<field.quarticChangeCm<<'\n';
    report(m,field,prefix(distance,"Cartesian"));
    std::cerr<<elapsed()<<" s total\n";
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
