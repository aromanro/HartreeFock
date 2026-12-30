#include "CollisionParameters.h"
#include "GaussianMoment.h"
#include "CCWorkspace.h"
#include "MP2DipoleDetail.h"
#include "SpinOrbitalCCSD.h"
#include "RestrictedHartreeFock.h"
#include "SCFCancellation.h"
#include "Vibrations.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace HartreeFock {
namespace {
    void check(const std::atomic_bool* cancel) {
        if (cancel && *cancel) throw std::runtime_error("Collision parameter calculation cancelled.");
    }

    Systems::Molecule checkedPartner(const Systems::Molecule& molecule) {
        SurfaceSpec s;
        s.molecule=molecule;
        // Check the basis, geometry, field and restricted occupations.
        auto m=MoleculeAt(s,CoordinatesBohr(molecule));
        std::size_t charge=0;
        for (const auto& atom : m.atoms) charge+=atom.Z;
        if (charge!=m.ElectronsNumber())
            throw std::invalid_argument("Collision parameters require a neutral partner.");
        if (m.alphaElectrons==m.CountNumberOfContractedGaussians())
            throw std::invalid_argument("Collision response requires a basis with virtual orbitals.");
        // Full singlet TDHF retains all modes and the spatial MO integrals.
        if (SurfaceJobBytes(s,true)>(sizeof(void*)==8 ? 6144. : 384.)*1024*1024)
            throw std::length_error("Collision RHF/TDHF workspace exceeded. Use a smaller basis.");
        return m;
    }

    constexpr unsigned ccLimitMiB=6144;
    SurfaceSpec correctionSpec(const Systems::Molecule& m,const CollisionMomentOptions& options) {
        SurfaceSpec s;
        if(options.jobs<0 || (options.method!=CollisionMomentMethod::RHF &&
           options.method!=CollisionMomentMethod::MP2 && options.method!=CollisionMomentMethod::Composite))
            throw std::invalid_argument("Check the collision moment method and job count.");
        if(options.method!=CollisionMomentMethod::RHF)
            MP2DipoleDetail::checkRestrictedWorkspace(m.CountNumberOfContractedGaussians(),m.alphaElectrons);
        if(options.method!=CollisionMomentMethod::Composite) return s;
        if(!options.correctionBasis) throw std::invalid_argument("Choose a collision CCSD(T) correction basis.");
        s.molecule.spherical=m.spherical;
        s.molecule.alphaElectrons=m.alphaElectrons;
        s.molecule.betaElectrons=m.betaElectrons;
        for(const auto& a:m.atoms) {
            const auto* atom=options.correctionBasis->FindAtomByZ(a.Z);
            if(!atom) throw std::invalid_argument("Missing element in the collision CCSD(T) correction basis.");
            s.molecule.atoms.push_back(*atom);
        }
        s.molecule=MoleculeAt(s,CoordinatesBohr(m));
        s.method=PostHFMethod::CCSD_T;
        s.useLotsOfMemory=true;
        s.useOrthonormalBasis=false;
        const int occupied=m.ElectronsNumber(),virt=2*int(s.molecule.CountNumberOfContractedGaussians())-occupied;
        if(virt<=0) throw std::invalid_argument("Collision CCSD(T) correction requires virtual orbitals.");
        EOM::CheckWorkspace(occupied,virt,ccLimitMiB);
        return s;
    }

    // Operators for unit positive charge. The order is xx, yy, zz, xy, xz, yz.
    using Operators=std::array<Eigen::MatrixXd,6>;
    Operators quadrupoleOperators(const Systems::Molecule& m,const std::atomic_bool* cancel) {
        using Q = Orbitals::QuantumNumbers::QuantumNumbers;
        std::vector<const Orbitals::ContractedGaussianOrbital*> ao;
        for (const auto& atom : m.atoms)
            for (const auto& shell : atom.shells)
                for (const auto& orbital : shell.basisFunctions) ao.push_back(&orbital);
        Operators op;
        for(auto& q:op) q.resize(ao.size(),ao.size());
        for (std::size_t i=0; i<ao.size(); ++i) {
            check(cancel);
            for (std::size_t j=0; j<=i; ++j) {
                std::array<double,6> r{};
                for (const auto& a : ao[i]->gaussianOrbitals)
                    for (const auto& b : ao[j]->gaussianOrbitals) {
                        const Q x=a.angularMomentum, y=b.angularMomentum;
                        const auto& c=a.center;
                        // Mixed products are separable. For x^2 use
                        // x(x-A_x)+A_x x, retaining the original normalization.
                        GaussianIntegrals::GaussianMoment s(a.alpha,b.alpha,c,b.center,
                                                           Q(x.l+1,x.m+1,x.n+1),y);
                        const double w=a.normalizationFactor*a.coefficient*
                                              b.normalizationFactor*b.coefficient;
                        r[0]+=w*(s.getMomentX(Q(x.l+1,x.m,x.n),y)+c.X*s.getMomentX(x,y));
                        r[1]+=w*(s.getMomentY(Q(x.l,x.m+1,x.n),y)+c.Y*s.getMomentY(x,y));
                        r[2]+=w*(s.getMomentZ(Q(x.l,x.m,x.n+1),y)+c.Z*s.getMomentZ(x,y));
                        r[3]+=w*s.getMoment(x,y,true,true,false);
                        r[4]+=w*s.getMoment(x,y,true,false,true);
                        r[5]+=w*s.getMoment(x,y,false,true,true);
                    }
                for(int k=0;k<6;++k)
                    op[k](i,j)=op[k](j,i)=1.5*r[k]-(k<3 ? .5*(r[0]+r[1]+r[2]) : 0.);
            }
        }
        if(m.spherical) {
            const auto t=m.CartesianTransform();
            for(auto& q:op) q=t.transpose()*q*t;
        }
        return op;
    }

    Eigen::Matrix3d tensor(const std::array<double,6>& components) {
        const auto& [xx,yy,zz,xy,xz,yz]=components;
        Eigen::Matrix3d q;
        q<<xx,xy,xz,xy,yy,yz,xz,yz,zz;
        return q;
    }

    Eigen::Matrix3d quadrupole(const Systems::Molecule& m,const Eigen::MatrixXd& density,
                                const std::atomic_bool* cancel) {
        const auto op=quadrupoleOperators(m,cancel);
        std::array<double,6> values;
        for(int k=0;k<6;++k) values[k]=-density.cwiseProduct(op[k]).sum();
        Eigen::Matrix3d result=tensor(values);
        for(const auto& atom:m.atoms) {
            const auto& c=atom.position;
            const Eigen::Vector3d r(c.X,c.Y,c.Z);
            result+=atom.Z*(1.5*r*r.transpose()-.5*r.squaredNorm()*Eigen::Matrix3d::Identity());
        }
        return result;
    }

    void setup(RestrictedHartreeFock& hf,Systems::Molecule& m) {
        hf.UseDIIS=true;
        hf.normalIterAfterDIIS=0;
        hf.alpha=.5;
        hf.initGuess=.75;
        hf.useOrthonormalBasis=false;
        hf.integralsRepository.SetUseLotsOfMemory(true);
        hf.Init(&m);
    }

    // Drop exactly forbidden components before scheduling the expensive
    // probes. This test is about the COM, including for isotope substitutions.
    bool mirror(const Systems::Molecule& m,int axis) {
        for(const auto& a:m.atoms) {
            Eigen::Vector3d r(a.position.X,a.position.Y,a.position.Z);
            r[axis]=-r[axis];
            if(std::none_of(m.atoms.begin(),m.atoms.end(),[&](const auto& b) {
                return a.Z==b.Z && (r-Eigen::Vector3d(b.position.X,b.position.Y,b.position.Z)).norm()<1.e-11;
            })) return false;
        }
        return true;
    }

    void addCorrection(CollisionParameters& p,const SurfaceSpec& s,int jobs,
                       const std::atomic_bool* cancel,const PropertyProgress& progress) {
        const auto& m=s.molecule;
        if(m.atoms.size()==1) return; // closed-shell atom
        std::array<bool,3> plane;
        int axial=-1;
        std::vector<int> probes;
        for(int k=0;k<3;++k) {
            plane[k]=mirror(m,k);
            if(!plane[k]) probes.push_back(k);
            if(std::all_of(m.atoms.begin(),m.atoms.end(),[&](const auto& atom){
                Eigen::Vector3d r(atom.position.X,atom.position.Y,atom.position.Z);
                r[k]=0.;
                return r.norm()<1.e-11;
            })) axial=k;
        }
        // A traceless symmetric tensor has only two independent diagonals.
        // For a molecule on a coordinate axis only its axial value is needed.
        if(axial>=0) probes.push_back(3+axial);
        else {
            probes.push_back(3);
            probes.push_back(4);
            if(!plane[0] && !plane[1]) probes.push_back(6);
            if(!plane[0] && !plane[2]) probes.push_back(7);
            if(!plane[1] && !plane[2]) probes.push_back(8);
        }
        const auto op=quadrupoleOperators(m,cancel);
        std::array<std::array<double,2>,9> delta{};
        const auto step=[](int k) { return k<3 ? 2.e-4 : 1.e-5; };
        RunSurfaceJobs(jobs,2*probes.size(),SurfaceJobBytes(s),"Collision CCSD(T) - MP2 fields",
                       progress,cancel,[&](std::size_t i,const std::atomic_bool* stop) {
            const int k=probes[i/2];
            auto partner=m;
            RestrictedHartreeFock hf(500);
            SCFCancellation bridge(stop,hf);
            setup(hf,partner);
            check(stop);
            // +lambda times the physical moment gives -lambda times
            // the electronic operator. Nuclear and RHF terms cancel in
            // the correlation difference on the same perturbed orbitals.
            const auto& r=hf.GetMomentMatrix();
            const double lambda=(i%2 ? 1. : -1.)*step(k);
            hf.h-=lambda*(k>=3 ? op[k-3] : k==0 ? r.matrix : k==1 ? r.matrixY : r.matrixZ);
            if(!std::isfinite(hf.CalculateStable()) || !hf.converged)
                throw std::runtime_error("Collision correction reference did not converge.");
            const double mp=hf.CalculateMp2Energy();
            check(stop);
            SpinOrbitalCCSD cc(hf,ccLimitMiB);
            const double energy=cc.solve();
            delta[k][i%2]=energy+cc.triplesCorrection()-mp;
            check(stop);
        });
        auto derivative=[&](int k) { return (delta[k][1]-delta[k][0])/(2*step(k)); };
        std::array<double,6> q;
        for(int k=0;k<3;++k) p.dipoleAu[k]+=derivative(k);
        for(int k=0;k<6;++k) q[k]=derivative(k+3);
        if(axial>=0) {
            for(int k=0;k<3;++k) if(k!=axial) q[k]=-.5*q[axial];
        } else q[2]=-q[0]-q[1];
        p.quadrupoleAu+=tensor(q);
    }

    void validate(const CollisionParameters& p) {
        const auto& e=p.excitationHartree;
        const auto& f=p.oscillatorStrength;
        if (!e.size() || e.size()!=f.size() || !e.allFinite() || !f.allFinite() ||
            e.minCoeff()<=0. || f.minCoeff()<0. || f.maxCoeff()<=0.)
            throw std::invalid_argument("Collision response needs stable dipole-active TDHF excitations.");
    }
}

double CollisionParameters::alphaImaginaryAu(double omegaAu) const {
    if (!(omegaAu>=0. && std::isfinite(omegaAu)))
        throw std::invalid_argument("Expected a finite nonnegative imaginary frequency.");
    validate(*this);
    return (oscillatorStrength.array()/(excitationHartree.array().square()+omegaAu*omegaAu)).sum();
}

double DispersionC6(const CollisionParameters& a,const CollisionParameters& b) {
    validate(a);
    validate(b);
    // Integrate (3/pi) alpha_A(iu) alpha_B(iu) analytically, including
    // diagonal pairs for identical partners. No frequency cutoff.
    double sum=0.;
    for (Eigen::Index i=0; i<a.excitationHartree.size(); ++i) {
        const double e=a.excitationHartree[i];
        const auto g=b.excitationHartree.array();
        sum+=a.oscillatorStrength[i]/e * (b.oscillatorStrength.array()/(g*(e+g))).sum();
    }
    if (!(sum>0. && std::isfinite(1.5*sum)))
        throw std::runtime_error("Invalid collision dispersion coefficient.");
    return 1.5*sum;
}

void ValidateCollisionMolecule(const Systems::Molecule& molecule,const CollisionMomentOptions& options) {
    correctionSpec(checkedPartner(molecule),options);
}

CollisionParameters CalculateCollisionParameters(const Systems::Molecule& molecule,
        const Eigen::VectorXd& massesU,const std::atomic_bool* cancel,const PropertyProgress& progress,
        const CollisionMomentOptions& options) {
    check(cancel);
    auto m=checkedPartner(molecule);
    const auto masses=massesU.size() ? massesU : IsotopeMasses(molecule);
    if (!masses.size() || masses.size()!=Eigen::Index(molecule.atoms.size()) ||
        !(masses.minCoeff()>0.) || !std::isfinite(masses.sum()))
        throw std::invalid_argument("Supply one positive isotope mass per collision partner atom.");
    Vector3D<double> center(0.,0.,0.);
    for (Eigen::Index i=0; i<masses.size(); ++i) center+=m.atoms[i].position*masses[i];
    center/=masses.sum();
    for (auto& atom : m.atoms) atom.SetPosition(atom.position-center);
    const auto correction=correctionSpec(m,options);
    const std::size_t occupied=m.alphaElectrons, n=m.CountNumberOfContractedGaussians();

    const auto stage=[&](const char* name, std::size_t done) {
        check(cancel);
        if (progress) progress(name,done,1);
        check(cancel);
    };
    CollisionParameters p;
    p.momentMethod=options.method;
    {
        RestrictedHartreeFock hf(500);
        SCFCancellation bridge(cancel,hf);
        stage("Collision partner RHF",0);
        setup(hf,m);
        check(cancel);
        const double energy=hf.CalculateStable();
        stage("Collision partner RHF",1);
        if (!hf.converged || !std::isfinite(energy))
            throw std::runtime_error("Collision partner RHF did not converge.");
        const bool mp2=options.method!=CollisionMomentMethod::RHF;
        const char* moments=mp2 ? "Collision relaxed MP2 multipoles" : "Collision partner multipoles";
        stage(moments,0);
        if(mp2) {
            Eigen::MatrixXd relaxation;
            p.mp2DipoleAu=p.dipoleAu=MP2DipoleDetail::selectiveDipole(hf,&relaxation);
            p.mp2QuadrupoleAu=p.quadrupoleAu=quadrupole(m,hf.DensityMatrix+relaxation,cancel);
        } else {
            const auto dipole=hf.GetMoment();
            p.dipoleAu=Eigen::Vector3d(dipole.X,dipole.Y,dipole.Z);
            p.quadrupoleAu=quadrupole(m,hf.DensityMatrix,cancel);
        }
        if (!p.quadrupoleAu.allFinite() || !p.dipoleAu.allFinite())
            throw std::runtime_error("Nonfinite collision multipoles.");
        stage(moments,1);
        stage("Collision partner singlet TDHF",0);
        const auto spectrum=PostHFSpectrum(hf,PostHFMethod::TDHF,{});
        check(cancel);
        if (spectrum.transitions.size()!=occupied*(n-occupied))
            throw std::runtime_error("Incomplete singlet TDHF response for collision partner.");
        p.excitationHartree.resize(spectrum.transitions.size());
        p.oscillatorStrength.resize(spectrum.transitions.size());
        for (std::size_t i=0; i<spectrum.transitions.size(); ++i) {
            const auto& tr=spectrum.transitions[i];
            p.excitationHartree[i]=tr.energy;
            p.oscillatorStrength[i]=tr.getOscillatorStrength();
        }
        p.alphaAu=p.alphaImaginaryAu(0.);
        if (!(p.alphaAu>0. && std::isfinite(p.alphaAu)))
            throw std::runtime_error("Invalid collision polarizability.");
        stage("Collision partner singlet TDHF",1);
    } // release the large reference and TDHF workspace before parallel fields
    if(options.method==CollisionMomentMethod::Composite)
        addCorrection(p,correction,options.jobs,cancel,progress);
    check(cancel);
    if(!p.quadrupoleAu.allFinite() || !p.dipoleAu.allFinite())
        throw std::runtime_error("Nonfinite corrected collision multipoles.");
    return p;
}
}
