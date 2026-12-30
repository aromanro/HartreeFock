#include "MolecularCollisions.h"
#include "PropertyJob.h"
#include "WaterCollisions.h"
#include "CO2Collisions.h"
#include "Constants.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    void require(bool ok,const char* msg) {
        if(!ok) throw std::runtime_error(msg);
    }
    void close(double a,double b,double tolerance,const char* msg) {
        require(std::abs(a-b)<=tolerance,msg);
    }

    void dipoleLimit() {
        // Remove dispersion and induction in a synthetic limit. This has
        // to reproduce the independent dipole-only water implementation.
        NormalModes m;
        m.rotor=Rotor::Asymmetric;
        m.massesU=Eigen::Vector3d(15.99491461957,1.00782503223,1.00782503223);
        m.rotationalCm={28.,14.,9.4};
        m.exchangeAxis=1;
        CollisionParameters p;
        p.dipoleAu[1]=.73;
        p.excitationHartree=Eigen::VectorXd::Ones(1);
        p.oscillatorStrength=Eigen::VectorXd::Constant(1,1.e-14);
        p.alphaAu=p.alphaImaginaryAu(0.);
        const auto water=WaterSelfCollisions(296.,.73,m.rotationalCm,1,6);
        const auto rates=MolecularCollisions({m,p,1.,3.},nullptr,1.,296.,6);
        close(rates.capture,water.capture,1.e-12,"Incorrect dipolar capture limit");
        for(size_t i=0;i<water.levels.size();++i)
            close(rates.levels[i].loss,water.levels[i].loss,3.e-5,"Incorrect dipolar transfer limit");
        // Check the accelerated dense-rotor bath against the direct sum,
        // including both collision ranks and two additional guard shells.
        p.quadrupoleAu.diagonal()=Eigen::Vector3d(1.,-.3,-.7);
        const auto direct=MolecularCollisions({m,p},nullptr,1.,296.,3);
        const auto fast=MolecularCollisions({m,p},nullptr,1.,296.,18);
        for(size_t i=0;i<direct.levels.size();++i)
            close(direct.levels[i].loss,fast.levels[i].loss,3.e-5,"Dense collision bath changed transfer");
    }

    void quadrupoleLimit() {
        // Match the independently integrated QQ-only CO2 model with
        // identical inputs on the common |l|=0 ladder. The general
        // |l|=1 ladder also contains allowed rank-two delta-J=1 paths.
        NormalModes m;
        m.rotor=Rotor::Linear;
        m.massesU=Eigen::VectorXd::Constant(1,44.0095);
        m.rotationalCm={0.,.39,.39};
        CollisionParameters p;
        p.quadrupoleAu.diagonal()=-3.0743574600459542*Eigen::Vector3d(1.,-.5,-.5);
        p.excitationHartree=Eigen::VectorXd::Ones(1);
        p.oscillatorStrength=Eigen::VectorXd::Constant(1,std::sqrt(142.53282220188652/.75));
        p.alphaAu=p.alphaImaginaryAu(0.);
        const auto co2=CO2SelfCollisions(296.,.39,40,1,nullptr,96);
        const auto r=MolecularCollisions({m,p,1.,0.},nullptr,1.,296.,40,3);
        for(int l:{2,3}) {
            const auto& hot=r.levels.at(r.index(l,l));
            require(hot.jump(r.index(l+2,l),2)!=nullptr && hot.loss>0.,"Missing hot-band ladder");
            for(const auto& jump:hot.jumps)
                require(jump.target/r.stride==l,"Transfer between bending ladders");
        }
        close(r.capture,co2.capture,1.e-9,"Incorrect QQ capture limit");
        for(int j=1;j<=40;++j) for(int l=0;l<=1;++l) {
            const auto& level=r.levels.at(r.index(j,l));
            if(!l) close(level.loss,co2.rates[l][j].loss(),1.e-5,"Incorrect QQ transfer limit");
            else if(j==1) require(level.jump(r.index(2,1),2)!=nullptr,"Missing perpendicular QQ transfer");
            for(const auto& t:level.jumps)
                require(t.rank==2 && (l || std::abs(t.target-j)==2),"Forbidden QQ transfer");
        }
    }

    template<class F> void reject(F action) {
        try { action(); } catch(const std::invalid_argument&) { return; }
        throw std::runtime_error("Invalid molecular collision request accepted");
    }

    void topTest(const Chemistry::Basis& basis) {
        std::istringstream input("4\nammonia\nN 0 0 .4\nH .94 0 0\nH -.47 .8140638796 0\nH -.47 -.8140638796 0\n");
        const auto m=ReadXYZ(input,basis,GeometryUnit::Angstrom);
        const auto p=CalculateCollisionParameters(m);
        auto modes=AnalyzeVibrations(m,Eigen::MatrixXd::Zero(12,12));
        require(modes.rotor==Rotor::Oblate && p.dipoleAu.norm()>.1 && p.quadrupoleAu.norm()>.1,
                "Missing symmetric top multipole");
        const auto r=MolecularCollisions({modes,p},nullptr,1.,296.,8);
        require(r.levels.size()==81 && r.levels[0].loss>0. && r.levels[0].jump(r.index(1,2),1),
                "Molecular top transfer ladder");
        // A rigid parallel test band for this electronic system.
        modes.marginal=0;
        modes.frequenciesCm=Eigen::VectorXd::Constant(1,1200.);
        modes.intensities=Eigen::VectorXd::Ones(1);
        modes.dipoleDerivatives=p.dipoleAu.normalized();
        RotorModel rotor;
        rotor.maxLowerJ=7;
        const auto bands=RotationalBands(modes,296.,nullptr,1.,1.,IRIntensityUnit::KmPerMol,rotor);
        const auto lines=MolecularGasLines(bands,modes.massesU.sum(),r,true);
        require(std::any_of(lines.begin(),lines.end(),[](const auto& l){return l.transferFromPrevious!=0.;}),
                "Missing top line mixing");
        const auto links=std::count_if(lines.begin(),lines.end(),[](const auto& l){return l.transferFromPrevious!=0.;});
        std::cout<<"NH3 test band, capture "<<r.capture<<", links "<<links<<'\n';
        auto silent=p;
        silent.dipoleAu.setZero();
        silent.quadrupoleAu.setZero();
        const auto common=MolecularCollisions({modes,silent},nullptr,1.,296.,8);
        const auto independent=MolecularGasLines(bands,modes.massesU.sum(),common,true);
        for(const auto& l:independent)
            require(!l.transferFromPrevious && l.selfHwhmCmPerAtm==common.capture,"Spurious zero-moment transfer");
    }

    void mixtureTest(const Chemistry::Basis& basis) {
        std::istringstream input("2\nhydrogen fluoride\nH 0 0 0\nF 0 0 0.92\n");
        PropertyJob j;
        j.task=PropertyTask::Infrared;
        j.surface.molecule=ReadXYZ(input,basis,GeometryUnit::Angstrom);
        j.surface.molecule.spherical=true;
        j.derivatives.hessian=j.derivatives.dipoleJacobian=DerivativeMethod::Analytical;
        j.molecularCollisions=true;
        j.partnerBasis=basis;
        j.partnerXYZ="1\nopen shell\nH 0 0 0\n";
        reject([&]{CalculateProperties(j,nullptr,[](const auto&){
            throw std::runtime_error("Invalid bath started an optimization");});});
        j.partnerXYZ="2\nhydrogen\nH 0 0 0\nH 0 0 .74\n";
        const auto data=CalculateProperties(j);
        require(data.molecularParameters && data.partnerParameters && data.partnerGeometry &&
            data.partnerGeometry->spherical,"Missing molecular electronic data");
        const auto& hf=*data.molecularParameters;
        const auto& h2=*data.partnerParameters;
        require(hf.dipoleAu.norm()>.1 && h2.dipoleAu.norm()<1.e-9 &&
                h2.quadrupoleAu.norm()>.01,"Incorrect HF or H2 multipole");
        auto modes=AnalyzeVibrations(data.geometry,data.derivatives->hessian,data.derivatives->dipoleJacobian);
        const auto bath=AnalyzeVibrations(*data.partnerGeometry,Eigen::MatrixXd::Zero(6,6));
        const CollisionSpecies a{modes,hf},b{bath,h2};
        const auto self=MolecularCollisions(a,nullptr,1.,296.,16);
        const auto r=MolecularCollisions(a,&b,.2,296.,16,false,nullptr,1);
        const auto other=MolecularCollisions(a,&b,.6,296.,16,false,nullptr,3);
        const auto converged=MolecularCollisions({modes,hf,1.e-20,1.e-20},&b,.2,296.,16,false,nullptr,3,{},16);
        require(r.self.orientation>0. && r.foreign.orientation==0. && r.foreign.induction>0. &&
                r.foreign.dispersion>0. && r.self.width!=r.foreign.width,"Missing cross terms");
        close(r.capture,.2*self.capture+.8*r.foreign.width,1.e-14,"Partial pressure capture");
        for(int i=0;i<17;++i) {
            const auto& l=r.levels[i];
            close(other.levels[i].loss,.5*(self.levels[i].loss+l.loss),1.e-13,"Partial pressure transfer");
            close(l.loss,converged.levels[i].loss,1.e-6,"Mixed-rank quadrature or spin-weight normalization");
            for(const auto& t:l.jumps) {
                require(!t.rates[2],"Nonpolar H2 acquired a spurious dipole transfer");
                const auto& u=r.levels[t.target];
                const auto* back=u.jump(i,t.rank);
                require(back!=nullptr,"Missing reverse transfer");
                const double ratio=(2.*u.J+1)/(2.*l.J+1)*
                    std::exp((l.energyCm-u.energyCm)/(296.*BoltzmannHartreePerK*Spectral::wavenumberPerHartree));
                for(int k=0;k<4;++k) close(t.rates[k],ratio*back->rates[k],1.e-12,"Incorrect detailed balance");
            }
        }
        RotorModel rotor;
        rotor.maxLowerJ=15;
        auto bands=RotationalBands(modes,296.,nullptr,1.,1.,IRIntensityUnit::KmPerMol,rotor);
        const auto mixed=MolecularGasLines(bands,modes.massesU.sum(),r,true);
        int links=0;
        double sum=0.,area=0.;
        for(const auto& l:mixed) {
            links+=l.transferFromPrevious!=0.;
            require(l.selfHwhmCmPerAtm>=r.capture,"Width below capture limit");
            sum+=l.strengthKmPerMol;
        }
        require(links>0 && r.width(0,1)!=r.width(3,4),"Missing HF state dependence or mixing");
        InfraredMeasurement cell;
        cell.pressureAtm=.9;
        for(const auto& p:InfraredPoles(mixed,cell)) area+=p.absorption;
        close(area,sum,1.e-9*sum,"Mixed lines lost strength");
        std::cout<<"HF/STO-3G 296 K, C6 self "<<r.self.dispersion<<" and H2 "<<r.foreign.dispersion
                 <<", R(0) HWHM self "<<self.width(0,1)<<", 20% in H2 "<<r.width(0,1)
                 <<", R(3) "<<r.width(3,4)<<", links "<<links<<'\n';
        PropertyDisplay d;
        auto& p=d.infrared;
        d.resolveRotation=true;
        p.enabled=p.molecularWidths=p.molecularStateWidths=p.molecularLineMixing=true;
        p.partnerXYZ=j.partnerXYZ;
        p.moleFraction=.2;
        p.temperatureK=296.;
        p.sampleStepCm=1.;
        d.rotor=rotor;
        const auto result=PresentProperties(data,d);
        require(!result.plot.points.empty() && result.report.find("State-dependent molecular HWHM")!=std::string::npos
                && result.report.find("Line mixing on")!=std::string::npos,"Molecular gas cell report");
        p.molecularLineMixing=false;
        const auto unmixed=PresentProperties(data,d);
        require(unmixed.plot.points!=result.plot.points,"Line mixing had no effect");
        p.partnerOddWeight=3.;
        require(PresentProperties(data,d).plot.points!=unmixed.plot.points,"Buffer spin weights ignored");
        p.partnerOddWeight=-1.;
        reject([&]{ValidateInfraredOptions(p);});
        p.partnerOddWeight=1.;
        d.resolveRotation=false;
        reject([&]{PresentProperties(data,d);});
        p.molecularStateWidths=false;
        d.massesU=modes.massesU;
        d.massesU[0]*=2.;
        require(!PresentProperties(data,d).plot.points.empty(),"Unresolved collision isotope replot");
        p.partnerXYZ+=" ";
        reject([&]{PresentProperties(data,d);});
        p.partnerXYZ.clear();
        reject([&]{ValidateInfraredOptions(p);});
        p.moleFraction=1.;
        p.co2SelfWidth=true;
        reject([&]{ValidateInfraredOptions(p);});
        std::atomic_bool stop=true;
        try { MolecularCollisions(a,&b,.2,296.,16,false,&stop); }
        catch(const std::runtime_error&) { return; }
        throw std::runtime_error("Molecular collision cancellation ignored");
    }
}

void RunMolecularCollisionTests(const Chemistry::Basis& basis) {
    dipoleLimit();
    quadrupoleLimit();
    mixtureTest(basis);
    topTest(basis);
}
