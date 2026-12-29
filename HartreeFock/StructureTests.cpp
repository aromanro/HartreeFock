#include "EnergySurface.h"
#include "Constants.h"
#include "Relaxation.h"
#include <Eigen/Geometry>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    using Eigen::VectorXd;
    using Eigen::Vector3d;
    using Method = DerivativeMethod;

    void require(bool value, const char* message)
    {
        if (!value) throw std::runtime_error(message);
    }

    template<class Action>
    void reject(Action action)
    {
        try { action(); }
        catch (const std::invalid_argument&) { return; }
        catch (const std::runtime_error&) { return; }
        throw std::runtime_error("Invalid surface calculation was accepted.");
    }

    SurfaceSpec geometry(const Chemistry::Basis& basis, const std::string& xyz)
    {
        std::istringstream input(xyz);
        SurfaceSpec s;
        s.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr);
        return s;
    }

    void inputChecks(const Chemistry::Basis& basis, SurfaceSpec s)
    {
        const auto x=CoordinatesBohr(s.molecule);
        std::istringstream input("2\nAngstrom\nH 0 0 0\nH 0 0 0.7408480947616\n");
        auto angstrom=ReadXYZ(input,basis,GeometryUnit::Angstrom);
        require((CoordinatesBohr(angstrom)-x).norm()<1.e-12,"Incorrect XYZ conversion.");
        reject([&]{geometry(basis,"2\nshort\nH 0 0 0\n");});
        reject([&]{geometry(basis,"1\nmissing\nUnknown 0 0 0\n");});
        reject([&]{geometry(basis,"2\nclash\nH 0 0 0\nH 0 0 0\n");});
        const auto center=EvaluateSurface(s,x);
        std::atomic_bool cancel{true};
        reject([&]{Differentiate(s,center,{},&cancel);});
        reject([&]{EvaluateSurface(s,x.head(3));});
        auto changed=center;
        changed.coordinates[0]=1.;
        reject([&]{EvaluateSurface(s,x,&changed);});
        auto invalid=s;
        auto& primitives=invalid.molecule.atoms[0].shells[0].basisFunctions[0].gaussianOrbitals;
        primitives[0].alpha=-1.;
        reject([&]{MoleculeAt(invalid,x);});
        primitives.clear();
        reject([&]{MoleculeAt(invalid,x);});
        s.molecule.ElectricField.X=.01;
        reject([&]{EvaluateSurface(s,x);});
        s.molecule.ElectricField.X=0.;
        s.maxIterations=1;
        reject([&]{EvaluateSurface(s,x);});
        s.maxIterations=3000;
        DerivativeRequest bad;
        bad.gradient=Method::Numerical;
        bad.step=1.e-15;
        reject([&]{Differentiate(s,center,bad);});
        bad.step=1.4;
        try {
            Differentiate(s,center,bad);
            throw std::logic_error("Accepted a stencil with colliding nuclei.");
        } catch (const std::runtime_error& e) {
            require(std::string(e.what()).find("atom 1 z")!=std::string::npos,"Missing displacement diagnostic.");
        }
        require(EvaluateSurface(s,x,&center).coordinates==x,"Failed displacement modified its anchor.");
    }

    void checkHydrogen(SurfaceSpec s)
    {
        const auto x=CoordinatesBohr(s.molecule);
        const auto center=EvaluateSurface(s,x);
        require(std::abs(center.totalHartree+1.116714325063)<1.e-10,"Incorrect H2 energy.");
        auto moved=x;
        moved[5]=1.7;
        const auto anchored=DifferentiateTrial(s,moved,center,{});
        const auto again=Differentiate(s,anchored.center,{});
        require(anchored.evaluations==1 && anchored.center.stateOverlap<.999 &&
            again.minimumStateOverlap==anchored.center.stateOverlap &&
            (again.gradient-anchored.gradient).norm()<1.e-9,
            "Re-evaluating the gradient lost the incoming state overlap.");
        // Independent, normalized bonding orbital expression in phase_5_plan.md.
        const double g[]={.02842840984,.02844764653,.02845245547};
        const double h[]={.48203660861,.48200546841,.48199768362};
        DerivativeRequest r;
        r.gradient=r.hessian=r.dipoleJacobian=Method::Numerical;
        for (int i=0; i<3; ++i) {
            r.step=.01/(1<<i);
            const auto v=Differentiate(s,center,r);
            require(v.evaluations==72 && std::abs(v.gradient[5]-g[i])<1.e-9 &&
                std::abs(v.hessian(5,5)-h[i])<1.e-7 && v.dipoleJacobian.norm()<1.e-8,
                "H2 finite difference benchmark or axial solve reuse.");
        }
        r.step=.005;
        r.extrapolate=true;
        r.gradient=r.hessian=r.dipoleJacobian=Method::Compare;
        auto a=Differentiate(s,x,r);
        require(a.evaluations==145 && std::abs(a.gradient[5]-.02845405843)<1.e-9 &&
            std::abs(a.hessian(5,5)-.48199508871)<1.e-8 &&
            a.gradientComparison->maximum<1.e-8 && a.hessianComparison->maximum<1.e-7 &&
            a.dipoleComparison->maximum<1.e-7 && a.gradientComparison->fine.size()==6 &&
            std::abs(a.gradientComparison->coarse(5,0)-g[1])<1.e-9 &&
            a.gradientComparison->rms<=a.gradientComparison->maximum && a.gradientParts &&
            (a.gradientParts->core+a.gradientParts->eri+a.gradientParts->pulay+
                a.gradientParts->nuclear-a.gradient).norm()<1.e-11,
            "H2 analytical versus numerical comparison.");
        s.seedFromAnchor=true;
        s.useOrthonormalBasis=true;
        r.hessian=Method::GradientDifference;
        auto b=Differentiate(s,x,r);
        require(b.evaluations==25 && (a.hessian-b.hessian).norm()<1.e-7 &&
            b.hessianAsymmetry<1.e-7 && (a.gradient-b.gradient).norm()<1.e-9,
            "H2 Hessian from analytical gradients.");
        s.restricted=false;
        s.addAsymmetry=false;
        r.hessian=Method::None;
        auto uhf=Differentiate(s,x,r);
        require((a.gradient-uhf.gradient).norm()<1.e-8,"Closed-shell UHF gradient limit.");
        s.molecule.betaElectrons=0;
        r.hessian=Method::Compare;
        auto ion=Differentiate(s,x,r);
        require(ion.gradientComparison->maximum<1.e-7 && ion.hessianComparison->maximum<1.e-6 &&
            ion.dipoleComparison->maximum<1.e-6 &&
            (ion.dipoleJacobian.leftCols(3)+ion.dipoleJacobian.rightCols(3)-
                Eigen::Matrix3d::Identity()).norm()<1.e-8,"H2+ response or dipole translation sum.");
        std::cout<<"H2 max gradient and Hessian differences "<<a.gradientComparison->maximum
            <<" "<<a.hessianComparison->maximum<<"\n";
    }

    void checkCartesian(SurfaceSpec s)
    {
        auto x=CoordinatesBohr(s.molecule);
        DerivativeRequest r;
        r.extrapolate=true;
        r.gradient=r.hessian=r.dipoleJacobian=Method::Compare;
        const auto a=Differentiate(s,x,r);
        require(a.gradientComparison->maximum<1.e-6 && a.hessianComparison->maximum<1.e-5 &&
            a.dipoleComparison->maximum<1.e-5,"Cartesian energy versus response derivatives.");
        Vector3d sum=Vector3d::Zero(), torque=Vector3d::Zero();
        const Eigen::Matrix3d rotation=Eigen::AngleAxisd(.83,Vector3d(1.,.2,.7).normalized()).toRotationMatrix();
        for (int i=0; i<x.size(); i+=3) {
            const Vector3d g=a.gradient.segment<3>(i);
            sum+=g;
            torque+=x.segment<3>(i).cross(g);
            x.segment<3>(i)=(rotation*x.segment<3>(i)+Vector3d(.4,-1.3,.16)).eval();
        }
        require(sum.norm()<1.e-7 && torque.norm()<1.e-7,"Net force or torque in zero field.");
        r.hessian=r.dipoleJacobian=Method::None;
        s.useOrthonormalBasis=true;
        s.seedFromAnchor=true;
        auto b=Differentiate(s,x,r);
        require(std::abs(a.center.totalHartree-b.center.totalHartree)<1.e-8 &&
            b.gradientComparison->maximum<1.e-6,"Rigid motion, SCF metric or warm-start mismatch.");
        for (int i=0; i<x.size(); i+=3)
            require((rotation*a.gradient.segment<3>(i)-b.gradient.segment<3>(i)).norm()<1.e-7,
                "Cartesian gradient rotation covariance.");
        std::cout<<"Cartesian comparison "<<a.gradientComparison->maximum<<" "
            <<a.hessianComparison->maximum<<" "<<a.dipoleComparison->maximum<<"\n";
    }

    void compareMinima(SurfaceSpec s)
    {
        s.seedFromAnchor=true;
        OptimizationOptions o;
        const auto analytical=OptimizeGeometry(s,o);
        o.gradient=Method::Numerical;
        const auto numerical=OptimizeGeometry(s,o);
        require(analytical.converged && numerical.converged &&
            analytical.history.back().maxGradient<o.gradientTolerance &&
            numerical.history.back().maxGradient<o.gradientTolerance &&
            std::abs(analytical.point.totalHartree-numerical.point.totalHartree)<1.e-8,
            "Geometry optimization or agreement between gradient providers.");
        for (const auto* solution : {&analytical,&numerical}) {
            const auto& last=solution->history.back();
            require(last.maxDisplacement<=o.stepTolerance || std::abs(last.energyChange)<=o.energyTolerance,
                "Optimizer converged on a predicted step instead of a measured displacement or energy change.");
        }
        require(analytical.evaluations==analytical.history.size()+analytical.rejectedSteps,
            "Analytical geometry optimization repeated a trial solve.");
        const auto& a=analytical.point.coordinates;
        const auto& b=numerical.point.coordinates;
        for (int i=3; i<a.size(); i+=3) for (int j=0; j<i; j+=3)
            require(std::abs((a.segment<3>(i)-a.segment<3>(j)).norm()-
                (b.segment<3>(i)-b.segment<3>(j)).norm())<1.e-5,"Different optimized internal geometry.");
        if (a.size()==6) require(std::abs((a.tail<3>()-a.head<3>()).norm()-1.34591936)<1.e-5 &&
            std::abs(analytical.point.totalHartree+1.11750588512)<1.e-9,"Incorrect H2 minimum.");
        for (size_t j=1; j<analytical.history.size(); ++j)
            require(analytical.history[j].energyChange<=0. &&
                analytical.history[j].maxDisplacement<=o.stepLimit+1.e-12,"Invalid BFGS acceptance.");
    }

    void checkRollback(SurfaceSpec s)
    {
        OptimizationOptions o;
        o.maxTrials=1;
        s.minimumOverlap=.999999999;
        const auto rejected=OptimizeGeometry(s,o);
        require(!rejected.converged && rejected.rejectedSteps==1 &&
            rejected.point.coordinates==CoordinatesBohr(s.molecule),"Failed trial modified accepted state.");
        s.minimumOverlap=.5;
        std::atomic_bool stop{false};
        o.progress=[&](const OptimizationStep&) { stop=true; };
        const auto stopped=OptimizeGeometry(s,o,&stop);
        require(!stopped.converged && stopped.history.size()==1,"Cancellation modified the accepted point.");
        s.molecule=MoleculeAt(s,stopped.point.coordinates);
        require(OptimizeGeometry(s).converged,"Could not restart a cancelled optimization.");
    }

    void checkCorrelated(SurfaceSpec h2, SurfaceSpec lih)
    {
        const auto x=CoordinatesBohr(h2.molecule);
        h2.method=PostHFMethod::MP2;
        auto mp=EvaluateSurface(h2,x);
        require(mp.totalHartree<mp.referenceHartree && mp.dipoleSource==DipoleSource::Unavailable,
            "Incorrect MP2 surface or unlabelled HF property.");
        reject([&]{Differentiate(h2,mp,{});});
        DerivativeRequest r;
        r.gradient=r.dipoleJacobian=Method::Numerical;
        reject([&]{Differentiate(h2,mp,r);});
        h2.allowReferenceDipole=true;
        auto diff=Differentiate(h2,x,r);
        require(diff.center.dipoleSource==DipoleSource::ReferenceHF &&
            std::abs(diff.gradient[5]-.02844764653)>1.e-4,"MP2 missing at displaced points.");
        h2.method=PostHFMethod::FCI;
        auto ci=EvaluateSurface(h2,x);
        require(std::abs(ci.totalHartree+1.137275943617)<1.e-9 && ci.dipole.norm()<1.e-9 &&
            ci.dipoleSource==DipoleSource::CI,"FCI surface total or dipole.");
        auto dormant=h2;
        dormant.ci.active={1};
        dormant.ci.correction=MRPT2Method::StronglyContractedNEVPT2;
        require(std::abs(EvaluateSurface(dormant,x,&ci).totalHartree-ci.totalHartree)<1.e-10,
            "Dormant CAS settings changed an FCI trial.");
        // For two electrons CCSD is exact in this basis and triples vanish.
        for (auto method : {PostHFMethod::CCSD,PostHFMethod::CCSD_T}) {
            h2.method=method;
            require(std::abs(EvaluateSurface(h2,x).totalHartree-ci.totalHartree)<1.e-8,
                "Two-electron CC surface total.");
        }
        h2.method=PostHFMethod::FCI;
        h2.quantity=CIScanQuantity::Gap;
        reject([&]{EvaluateSurface(h2,x);});

        lih.method=PostHFMethod::CASSCF;
        lih.quantity=CIScanQuantity::ExcitedTotal;
        lih.ci.inactive={0};
        lih.ci.active={1,2};
        lih.ci.weights={1.,1.};
        VectorXd z=CoordinatesBohr(lih.molecule);
        const auto initial=EvaluateSurface(lih,z);
        auto changed=lih;
        changed.ci.weights={1.};
        DerivativeRequest reuse;
        reuse.gradient=Method::None;
        reject([&]{Differentiate(changed,initial,reuse);});
        z[5]=3.1;
        auto plus=EvaluateSurface(lih,z,&initial);
        z[5]=0.;
        reject([&]{EvaluateSurface(lih,z,&initial);});
        z[5]=2.9;
        auto minus=EvaluateSurface(lih,z,&initial);
        auto repeatMinus=EvaluateSurface(lih,z,&initial);
        z[5]=3.1;
        auto repeatPlus=EvaluateSurface(lih,z,&initial);
        require(std::abs(initial.totalHartree+7.725588466719)<3.e-7 &&
            std::abs(plus.gapHartree-(7.853203247505-7.726957978916))<3.e-7 &&
            plus.transitionDipole.dot(initial.transitionDipole)>0. &&
            (plus.transitionDipole-repeatPlus.transitionDipole).norm()<1.e-10 &&
            std::abs(minus.totalHartree-repeatMinus.totalHartree)<1.e-10 &&
            (plus.dipole-repeatPlus.dipole).norm()<1.e-10 &&
            (plus.dipole-plus.transitionDipole).norm()>.1,
            "SA-CASSCF tracking, rejected trials or signed moments.");
        lih.allowReferenceDipole=true;
        lih.ci.correction=MRPT2Method::StronglyContractedNEVPT2;
        z[5]=3.;
        const auto corrected=EvaluateSurface(lih,z);
        lih.quantity=CIScanQuantity::GroundTotal;
        const auto ground=EvaluateSurface(lih,z);
        require(std::abs(corrected.gapHartree-.131952020217)<1.e-6 &&
            std::abs(corrected.totalHartree-corrected.gapHartree-ground.totalHartree)<1.e-8 &&
            corrected.dipoleSource==DipoleSource::ParentCI && ground.dipoleSource==DipoleSource::ParentCI,
            "Ground and tracked excited SC-NEVPT2 surface corrections or dipole labels.");
    }

    void scalarSurface(SurfaceSpec s)
    {
        const auto x=CoordinatesBohr(s.molecule);
        for (bool ci : {false,true}) {
            if (ci) s.method=PostHFMethod::FCI;
            s.scalarCorrection=false;
            auto parent=EvaluateSurface(s,x);
            s.scalarCorrection=true;
            auto result=EvaluateSurface(s,x);
            require(result.massVelocity<0. && result.darwin>0. &&
                std::abs(parent.totalHartree+result.massVelocity+result.darwin-result.totalHartree)<1.e-10 &&
                result.dipoleSource==DipoleSource::Unavailable,
                "Scalar correction or parent-dipole labelling on a structural surface.");
            reject([&]{Differentiate(s,result,{});});
            DerivativeRequest r;
            r.gradient=Method::Numerical;
            auto fd=Differentiate(s,result,r);
            auto displaced=x;
            displaced[5]+=r.step;
            auto p=EvaluateSurface(s,displaced);
            displaced[5]-=2.*r.step;
            auto m=EvaluateSurface(s,displaced);
            require(std::abs(fd.gradient[5]-(p.totalHartree-m.totalHartree)/(2.*r.step))<1.e-8,
                "Inconsistent scalar surface at a displacement.");
        }
    }

    void relaxation(SurfaceSpec s)
    {
        s.seedFromAnchor=true;
        const auto x=CoordinatesBohr(s.molecule);
        for (bool ci : {false,true}) {
            s.method=ci ? PostHFMethod::CASCI : PostHFMethod::CIS;
            OptimizationOptions o;
            if (ci) {
                s.quantity=CIScanQuantity::ExcitedTotal;
                s.ci.inactive={0};
                s.ci.active={1,2};
                o.gradient=Method::Numerical;
            }
            const auto anchor=EvaluateSurface(s,x);
            const auto p=CalculateRelaxation(s,o,nullptr,{},&anchor,8,false,ci);
            auto incompatible=s;
            std::swap(incompatible.molecule.atoms[0],incompatible.molecule.atoms[1]);
            reject([&]{ReweightRelaxation(incompatible,p,p.groundModes.massesU);});
            const auto& g=p.ground.point;
            const auto& e=p.excited.point;
            require(p.ground.converged && p.excited.converged && p.lines.size()==9 &&
                p.gaps.zeroZero && p.gaps.relaxation>0. && p.gaps.absorption>p.gaps.adiabatic &&
                p.gaps.adiabatic>p.gaps.emission && std::abs(p.gaps.emission-e.gapHartree)<1.e-10 &&
                std::abs(p.gaps.absorption-p.excitedAtGround.gapHartree)<1.e-7 &&
                std::abs(*p.gaps.zeroZero-p.gaps.adiabatic-p.excitedModes.zpeHartree+
                    p.groundModes.zpeHartree)<1.e-10 && p.factors.has_value()==ci &&
                p.transform.has_value()==ci && p.displacement.huangRhys[0]>0.,
                "Relaxation state, energy differences, ZPE or vibrational lines.");
            // Frozen STO-3G regression. Independently re-evaluate both lower and
            // upper states at the final geometry to check the surface mapping.
            const Eigen::Vector4d expected=ci ?
                Eigen::Vector4d(-7.863608465975,-7.704271561079,-7.855397887214,-7.709403423499) :
                Eigen::Vector4d(-7.863382128911,-7.694232368093,-7.859289884740,-7.697078507722);
            const Eigen::Vector4d actual(g.totalHartree,p.excitedAtGround.totalHartree,
                p.groundAtExcitedHartree,e.totalHartree);
            auto lower=s;
            if (!ci) lower.method.reset();
            lower.quantity=CIScanQuantity::GroundTotal;
            require((actual-expected).cwiseAbs().maxCoeff()<1.e-6 &&
                std::abs(EvaluateSurface(lower,e.coordinates).totalHartree-actual[2])<1.e-8 &&
                std::abs(EvaluateSurface(s,e.coordinates,&anchor).totalHartree-actual[3])<1.e-8,
                "LiH four-energy relaxation regression.");
            std::cout<<"LiH "<<(ci ? "CASCI" : "CIS")<<" 0-0 energy "<<*p.gaps.zeroZero<<" hartree\n";
        }
    }
}

void runStructureTests(const std::filesystem::path& sto)
{
    Chemistry::Basis basis;
    basis.Load(sto.string());
    auto h2=geometry(basis,"2\nH2\nH 0 0 0\nH 0 0 1.4\n");
    const auto lih=geometry(basis,"2\nLiH\nLi 0 0 0\nH 0 0 3\n");
    const auto water=geometry(basis,"3\nwater\nO .1 0 0\nH 1.4 1.1 .2\nH -1.6 1.0 0\n");
    inputChecks(basis,h2);
    checkHydrogen(h2);
    checkCartesian(lih);
    checkCartesian(water);
    checkCorrelated(h2,lih);
    scalarSurface(h2);
    checkRollback(h2);
    for (double r : {1.,1.9}) {
        h2.molecule.atoms[1].SetPosition({0,0,r});
        compareMinima(h2);
    }
    compareMinima(water);
    relaxation(lih);
    std::cout<<"Surface, numerical derivatives, response, state matching and BFGS tests passed\n";
}
