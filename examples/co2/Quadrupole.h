#pragma once
#include "CO2Field.h"
#include "GaussianMoment.h"
#include "SurfaceJobs.h"

namespace co2 {
// z² - (x²+y²)/2 for a linear molecule on z. Multiplying each
// primitive by x_i uses its original normalization and one raised power.
inline Eigen::MatrixXd axialOperator(const Systems::Molecule& m) {
    using Orbital=Orbitals::ContractedGaussianOrbital;
    using Q=Orbitals::QuantumNumbers::QuantumNumbers;
    std::vector<const Orbital*> ao;
    for(const auto& atom:m.atoms) for(const auto& shell:atom.shells)
        for(const auto& o:shell.basisFunctions) ao.push_back(&o);
    Eigen::MatrixXd q(ao.size(),ao.size());
    auto raised=[](Q p,int axis) {
        if(axis==0 || axis<0) ++p.l;
        if(axis==1 || axis<0) ++p.m;
        if(axis==2 || axis<0) ++p.n;
        return p;
    };
    for(std::size_t i=0;i<ao.size();++i) for(std::size_t j=0;j<=i;++j) {
        double value=0.;
        for(const auto& a:ao[i]->gaussianOrbitals) for(const auto& b:ao[j]->gaussianOrbitals) {
            const Q x=a.angularMomentum,y=b.angularMomentum;
            GaussianIntegrals::GaussianMoment s(a.alpha,b.alpha,a.center,b.center,raised(x,-1),raised(y,-1));
            const auto term=[&](int k,double u,double v) {
                const auto l=raised(x,k),r=raised(y,k);
                return s.getOverlap(l,r)+u*s.getOverlap(x,r)+v*s.getOverlap(l,y)+u*v*s.getOverlap(x,y);
            };
            value+=a.normalizationFactor*a.coefficient*b.normalizationFactor*b.coefficient*
                (term(2,a.center.Z,b.center.Z)-.5*(term(0,a.center.X,b.center.X)+term(1,a.center.Y,b.center.Y)));
        }
        q(i,j)=q(j,i)=value;
    }
    const auto t=m.CartesianTransform();
    return t.transpose()*q*t;
}

// Positive perturbation couples to charge, hence -lambda*q for electrons.
// Keep the AO core in the original basis when installing the perturbation.
inline void quadrupole(const std::string& path,bool pure,double radius,const std::string& output) {
    using namespace HartreeFock;
    Chemistry::Basis basis;
    basis.Load(path);
    CO2 model(basis,pure);
    model.radius=radius;
    const auto m=MoleculeAt(model.s,model.position(0,0,0));
    const auto q=axialOperator(m);
    std::array<double,4> energy{},rhf{};
    constexpr double h=1.e-5;
    constexpr int steps[]={-2,-1,1,2};
    RunSurfaceJobs(4,4,model.workerBytes(false),"Quadrupole",{},nullptr,[&](std::size_t i,const std::atomic_bool*) {
        auto molecule=m;
        const double field=h*steps[i];
        RestrictedHartreeFock solver(500);
        solver.UseDIIS=true;
        solver.normalIterAfterDIIS=0;
        solver.alpha=.5;
        solver.initGuess=.75;
        solver.useOrthonormalBasis=false;
        solver.integralsRepository.SetUseLotsOfMemory(true);
        solver.Init(&molecule);
        solver.h-=field*q;
        if(!std::isfinite(solver.CalculateStable()) || !solver.converged)
            throw std::runtime_error("CO2 quadrupole reference failed.");
        rhf[i]=solver.GetTotalEnergy()+field*16.*radius*radius;
        energy[i]=rhf[i]+solver.CalculateMp2Energy();
    });
    const auto response=[&](const auto& e) { return ((e[0]-e[3])+8*(e[2]-e[1]))/(12*h); };
    std::ofstream out(output);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<"field_au,rhf_Eh,mp2_Eh,rhf_Q_au,mp2_Q_au,mp2_Q_half_step_au\n"<<std::setprecision(17);
    for(int i=0;i<4;++i)
        out<<steps[i]*h<<','<<rhf[i]<<','<<energy[i]<<','<<response(rhf)<<','<<response(energy)
           <<','<<(energy[2]-energy[1])/(2*h)<<'\n';
}
}
