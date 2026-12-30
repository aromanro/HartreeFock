#include "CollisionParameters.h"
#include "DirectTDHF.h"
#include "GaussianMoment.h"
#include "RestrictedHartreeFock.h"
#include "SpinOrbitalCCSD.h"
#include "Vibrations.h"

#include <Eigen/Geometry>
#include <cmath>
#include <numbers>
#include <sstream>
#include <stdexcept>

namespace {
    using namespace HartreeFock;

    void require(bool test,const char* message) {
        if (!test) throw std::runtime_error(message);
    }

    void close(double got,double expected,const char* message) {
        require(std::isfinite(got) && std::abs(got-expected)<1.e-8*(1.+std::abs(expected)),message);
    }

    // Independent imaginary-frequency solves for the water partner. Integrate
    // its product with the atomic response by u = tan(theta) quadrature.
    void response(Systems::Molecule m,const CollisionParameters& water,const CollisionParameters& atom) {
        RestrictedHartreeFock hf;
        hf.UseDIIS=true;
        hf.normalIterAfterDIIS=0;
        hf.Init(&m);
        hf.CalculateStable();
        require(hf.converged,"Water reference for direct TDHF did not converge");
        const Spectral::DirectTDHF direct(hf);
        close(water.alphaAu,direct.evaluate().isotropic().real(),"Static collision polarizability");
        close(water.alphaImaginaryAu(.7),direct.evaluate(0.,.7).isotropic().real(),
              "Dynamic collision polarizability");
        constexpr int count=256;
        double cross=0.;
        for (int i=0; i<count; ++i) {
            const double u=std::tan((i+.5)*std::numbers::pi/(2.*count));
            cross+=direct.evaluate(0.,u).isotropic().real()*atom.alphaImaginaryAu(u)*(1.+u*u);
        }
        close(DispersionC6(water,atom),1.5*cross/count,"Casimir-Polder cross dispersion");
        close(DispersionC6(atom,water),DispersionC6(water,atom),"Collision partner interchange");
    }

    // Independent xy operator. Raise x on the bra and y on the ket,
    // then integrate overlaps instead of using the moment recurrence.
    Eigen::MatrixXd xyOperator(const Systems::Molecule& m) {
        std::vector<const Orbitals::ContractedGaussianOrbital*> ao;
        for(const auto& atom:m.atoms) for(const auto& shell:atom.shells)
            for(const auto& f:shell.basisFunctions) ao.push_back(&f);
        Eigen::MatrixXd xy=Eigen::MatrixXd::Zero(ao.size(),ao.size());
        for(size_t i=0;i<ao.size();++i) for(size_t j=0;j<ao.size();++j)
            for(const auto& a:ao[i]->gaussianOrbitals) for(const auto& b:ao[j]->gaussianOrbitals) {
                const auto x=a.angularMomentum,y=b.angularMomentum;
                auto u=x,v=y;
                ++u.l;
                ++v.m;
                GaussianIntegrals::GaussianMoment integrals(a.alpha,b.alpha,a.center,b.center,u,v);
                xy(i,j)+=1.5*a.normalizationFactor*a.coefficient*b.normalizationFactor*b.coefficient*
                    (integrals.getOverlap(u,v)+a.center.X*integrals.getOverlap(x,v)
                    +b.center.Y*integrals.getOverlap(u,y)+a.center.X*b.center.Y*integrals.getOverlap(x,y));
            }
        const auto t=m.CartesianTransform();
        return t.transpose()*xy*t;
    }

    void correlated(const Chemistry::Basis& basis,const Systems::Molecule& m,
                    Systems::Molecule rotated,const Eigen::Matrix3d& rotation) {
        const CollisionMomentOptions mp{CollisionMomentMethod::MP2};
        const CollisionMomentOptions cc{CollisionMomentMethod::Composite,&basis,2};
        const auto p=CalculateCollisionParameters(m,{},nullptr,{},mp);
        size_t jobs=0;
        const auto c=CalculateCollisionParameters(m,{},nullptr,
            [&](const std::string& stage,size_t done,size_t total){
                if(stage.find("CCSD(T)")!=std::string::npos && done==total) jobs=done;
            },cc);
        require(jobs==6 && c.momentMethod==cc.method && p.momentMethod==mp.method,
                "Water should have three allowed independent CC moment components");
        require(c.mp2DipoleAu.isApprox(p.dipoleAu,1.e-10) &&
                c.mp2QuadrupoleAu.isApprox(p.quadrupoleAu,1.e-10) &&
                (c.dipoleAu-p.dipoleAu).norm()>1.e-5 && (c.quadrupoleAu-p.quadrupoleAu).norm()>1.e-5,
                "Missing composite moment correction or wrong base");
        close(DispersionC6(c,c),DispersionC6(p,p),"Moment correction changed dispersion");
        const auto b=CalculateCollisionParameters(rotated,{},nullptr,{},cc);
        require((b.dipoleAu-rotation*c.dipoleAu).norm()<2.e-6 &&
                (b.quadrupoleAu-rotation*c.quadrupoleAu*rotation.transpose()).norm()<2.e-6 &&
                std::abs(b.quadrupoleAu.trace())<1.e-9,"Correlated tensor rotation or translation");

        // Using the same basis on both sides makes the composite result
        // equal to the full CCSD(T) derivative. Include nuclear terms here.
        const auto masses=IsotopeMasses(rotated);
        Vector3D<double> center(0.,0.,0.);
        for(int i=0;i<masses.size();++i) center+=rotated.atoms[i].position*masses[i];
        center/=masses.sum();
        double qn=0.,dn=0.;
        for(auto& a:rotated.atoms) {
            a.SetPosition(a.position-center);
            qn+=1.5*a.Z*a.position.X*a.position.Y;
            dn+=a.Z*a.position.Y;
        }
        const auto xy=xyOperator(rotated);
        auto energy=[&](double field,bool q)->Eigen::Vector2d {
            RestrictedHartreeFock hf;
            hf.normalIterAfterDIIS=0;
            hf.useOrthonormalBasis=false;
            hf.Init(&rotated);
            hf.h-=field*(q ? xy : hf.GetMomentMatrix().matrixY);
            hf.CalculateStable();
            const double base=hf.GetTotalEnergy()+field*(q ? qn : dn);
            require(hf.converged,"Field reference not converged");
            const double e=hf.CalculateMp2Energy();
            SpinOrbitalCCSD solver(hf);
            const double ccEnergy=solver.solve();
            return {base+e,base+ccEnergy+solver.triplesCorrection()};
        };
        for(bool q:{false,true}) {
            constexpr double h=2.e-5;
            const Eigen::Vector2d derivative=(energy(h,q)-energy(-h,q))/(2*h);
            const Eigen::Vector2d moments=q ? Eigen::Vector2d(b.mp2QuadrupoleAu(0,1),b.quadrupoleAu(0,1))
                                            : Eigen::Vector2d(b.mp2DipoleAu.y(),b.dipoleAu.y());
            require((derivative-moments).norm()<2.e-6,"Collision moments disagree with total energy derivatives");
        }
        const Chemistry::Basis empty;
        for(const auto* wrong:std::array<const Chemistry::Basis*,2>{nullptr,&empty}) {
            bool rejected=false;
            try { ValidateCollisionMolecule(m,{CollisionMomentMethod::Composite,wrong}); }
            catch(const std::invalid_argument&) { rejected=true; }
            require(rejected,"Accepted a missing correction basis");
        }
        std::atomic_bool stop{false};
        try {
            CalculateCollisionParameters(m,{},&stop,[&](const std::string& s,size_t,size_t) {
                if(s.find("CCSD(T)")!=std::string::npos) stop=true;
            },cc);
        } catch(const std::runtime_error&) {
            if(stop) return;
            throw;
        }
        throw std::runtime_error("CC moment cancellation ignored");
    }
}

void RunCollisionParameterTests(const Chemistry::Basis& basis) {
    using namespace HartreeFock;
    std::istringstream input("3\nwater\nO 0 0 0\nH 1.4 1.1 0\nH -1.4 1.1 0\n");
    auto m=ReadXYZ(input,basis,GeometryUnit::Bohr);
    const auto x=CoordinatesBohr(m);
    const auto p=CalculateCollisionParameters(m);
    require(p.dipoleAu.y()>0. && std::abs(p.dipoleAu.x())<1.e-8 && std::abs(p.dipoleAu.z())<1.e-8,
            "Water dipole axis or charge sign");
    require(p.quadrupoleAu(0,0)>0. && p.quadrupoleAu(2,2)<0. &&
            std::abs(p.quadrupoleAu.trace())<1.e-10 &&
            p.quadrupoleAu.isApprox(p.quadrupoleAu.transpose()),"Water quadrupole convention");
    require(p.alphaAu>p.alphaImaginaryAu(.5) && p.alphaImaginaryAu(.5)>0. &&
            DispersionC6(p,p)>0.,"Water response sign or frequency dependence");

    const Eigen::Matrix3d r=Eigen::AngleAxisd(.78,Eigen::Vector3d(1.,2.,3.).normalized()).toRotationMatrix();
    auto rotated=m;
    rotated.spherical=true;
    for (std::size_t i=0; i<m.atoms.size(); ++i) {
        const Eigen::Vector3d q=r*x.segment<3>(3*i)+Eigen::Vector3d(3.,-4.,2.);
        rotated.atoms[i].SetPosition({q.x(),q.y(),q.z()});
    }
    const auto before=CoordinatesBohr(rotated);
    const auto b=CalculateCollisionParameters(rotated);
    correlated(basis,m,rotated,r);
    require(CoordinatesBohr(rotated)==before,"Collision calculation moved the caller's molecule");
    require(b.dipoleAu.isApprox(r*p.dipoleAu,1.e-8) &&
            b.quadrupoleAu.isApprox(r*p.quadrupoleAu*r.transpose(),1.e-8),
            "Collision multipoles fail rigid motion");
    close(b.alphaAu,p.alphaAu,"Polarizability fails rigid motion");
    close(DispersionC6(b,b),DispersionC6(p,p),"Self dispersion fails rigid motion");

    // Isotope substitution moves the quadrupole origin, not the electronic state.
    Eigen::VectorXd masses=IsotopeMasses(m);
    const Eigen::Map<const Eigen::Matrix<double,3,Eigen::Dynamic>> xyz(x.data(),3,masses.size());
    const Eigen::Vector3d old=xyz*masses/masses.sum();
    masses[1]*=2.;
    const Eigen::Vector3d d=xyz*masses/masses.sum()-old;
    const auto isotope=CalculateCollisionParameters(m,masses);
    const Eigen::Matrix3d shifted=p.quadrupoleAu-1.5*(d*p.dipoleAu.transpose()+p.dipoleAu*d.transpose())
        +d.dot(p.dipoleAu)*Eigen::Matrix3d::Identity();
    require(isotope.quadrupoleAu.isApprox(shifted,1.e-8) && isotope.dipoleAu.isApprox(p.dipoleAu,1.e-8),
            "Collision multipoles use the wrong mass center");

    // A one-function He basis has no virtual shell. Supply a small test
    // basis with dipole-active p functions and a real spherical d shell.
    Chemistry::Basis helium;
    std::istringstream shells("BASIS Spherical\nHe SP\n1 1 1\nHe D\n.8 1\nEND\n");
    helium.Load(shells);
    Systems::Molecule he;
    he.atoms=helium.atoms;
    he.spherical=true;
    he.Init();
    const auto atom=CalculateCollisionParameters(he);
    require(atom.dipoleAu.norm()<1.e-9 && atom.quadrupoleAu.norm()<1.e-9 &&
            atom.excitationHartree.size()==8 && atom.alphaAu>0.,"Spherical closed-shell atom response");
    response(m,p,atom);

    auto reject=[](const Systems::Molecule& partner) {
        try { ValidateCollisionMolecule(partner); }
        catch (const std::invalid_argument&) { return; }
        throw std::runtime_error("Invalid collision partner accepted");
    };
    auto invalid=m;
    invalid.ElectricField.X=.01;
    reject(invalid);
    invalid=m;
    --invalid.alphaElectrons;
    reject(invalid);
    --invalid.betaElectrons;
    reject(invalid);
    std::istringstream minimal("1\nhelium\nHe 0 0 0\n");
    reject(ReadXYZ(minimal,basis,GeometryUnit::Bohr));
    std::atomic_bool stop{false};
    try {
        CalculateCollisionParameters(m,{},&stop,[&](const std::string&,std::size_t,std::size_t){ stop=true; });
    } catch (const std::runtime_error&) {
        if (stop) return;
        throw;
    }
    throw std::runtime_error("Collision parameter cancellation ignored");
}
