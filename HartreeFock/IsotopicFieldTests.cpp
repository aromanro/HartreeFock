#include "IsotopicField.h"
#include "Constants.h"
#include <cmath>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    using Eigen::Vector3d;
    using Eigen::VectorXd;

    void check(bool valid,const char* message)
    {
        if (!valid) throw std::runtime_error(message);
    }

    IsotopicField model()
    {
        // Synthetic symmetric X-Y-X with exactly known internal directions.
        IsotopicField parent;
        auto& m=parent.modes;
        auto& f=parent.field;
        m.rotor=Rotor::Linear;
        m.massesU=Vector3d(16.,12.,16.);
        m.modes.setZero(9,4);
        for (int i=0;i<3;++i) {
            const int j=i==2 ? 3 : i;
            m.modes(i,j)=m.modes(i+6,j)=std::sqrt(6./44.);
            m.modes(i+3,j)=-std::sqrt(32./44.);
        }
        m.modes(8,2)=std::sqrt(.5);
        m.modes(2,2)=-m.modes(8,2);
        f.modes={0,1,2,3};
        m.frequenciesCm=f.frequenciesCm=Eigen::Vector4d(650.,650.,1400.,2200.);
        f.cubicCm.setZero(4,16);
        f.quarticCm.setZero(16,16);
        f.dipole1.setZero(3,4);
        f.dipole2.setZero(3,16);
        f.dipole3.setZero(3,64);
        for (int i=0;i<2;++i) {
            f.cubicCm(i,4*i+2)=f.cubicCm(i,8+i)=f.cubicCm(2,5*i)=40.;
            f.dipole1(i,i)=.06;
        }
        f.quarticCm(15,15)=22.;
        f.dipole1(2,3)=.4;
        f.dipole2(2,11)=f.dipole2(2,14)=.03;
        f.dipole3(2,63)=.02;
        return parent;
    }

    void compare(const AnharmonicField& a,const AnharmonicField& b)
    {
        check(a.frequenciesCm.isApprox(b.frequenciesCm,1.e-11) &&
            a.cubicCm.isApprox(b.cubicCm,1.e-10) && a.quarticCm.isApprox(b.quarticCm,1.e-10) &&
            a.dipole1.isApprox(b.dipole1,1.e-10) && a.dipole2.isApprox(b.dipole2,1.e-10) &&
            a.dipole3.isApprox(b.dipole3,1.e-10),"Isotopic force/dipole tensor round trip.");
    }

    void asymmetricBend(const IsotopicField& ref,const IsotopicField& heavy,double r)
    {
        // Independent internal-coordinate check. For a pure transverse
        // displacement t of the isotopologue, the end-to-end vector is
        // 2r*(beta*t,0,1) and X1+X2-2Y is (slope*t,0,0). Projecting the
        // second vector along and across the first gives the parent modes.
        auto step=[](const NormalModes& m,int atom,int mode) {
            const int axis=mode==0 ? 0 : 2;
            return m.modes(3*atom+axis,mode)/std::sqrt(m.massesU[atom]*ElectronMassesPerU*
                m.frequenciesCm[mode]/Spectral::wavenumberPerHartree);
        };
        auto slope=[&](const NormalModes& m,int mode) {
            return step(m,0,mode)+step(m,2,mode)-2.*step(m,1,mode);
        };
        auto span=[&](const NormalModes& m,int mode) {
            return step(m,2,mode)-step(m,0,mode);
        };
        const double beta=span(heavy.modes,0)/(2.*r);
        const double b=slope(heavy.modes,0)/slope(ref.modes,0);
        const double a=beta*slope(heavy.modes,0)/slope(ref.modes,3);
        const double s=r*beta*beta/span(ref.modes,2);
        const auto& f=ref.field;
        const double fourth=12.*(-f.frequenciesCm[0]*b*b*beta*beta+f.frequenciesCm[2]*s*s+
            f.frequenciesCm[3]*a*a+f.cubicCm(0,2)*b*b*s);
        const double parallel=f.dipole1(2,3)*a-beta*f.dipole1(0,0)*b;
        check(std::abs(fourth)>1.e-5 && std::abs(heavy.field.quarticCm(0,0)-fourth)<1.e-10 &&
            std::abs(heavy.field.dipole2(2,0)-2.*parallel)<1.e-12 &&
            std::abs(heavy.field.dipole3(0,0)-6.*beta*parallel)<1.e-12,
            "The isotopic Eckart-frame correction must include both potential and vector dipole.");
    }

    void symmetrize(const VectorXd& x,const IsotopicField& ref)
    {
        compare(SymmetrizeLinearTriatomic(x,ref.modes,ref.field).field,ref.field);
        auto m=ref.modes;
        auto f=ref.field;
        m.modes.col(1)*=-1.;
        f.dipole1(1,1)*=-1.;
        f.dipole1(0,0)=.08;
        f.dipole1(2,2)=.02; // inversion-forbidden
        f.cubicCm(0,0)=5.;
        f.quarticCm(0,0)=8.; // projection of x^4 is 3/8 (x^2+y^2)^2
        const auto projected=SymmetrizeLinearTriatomic(x,m,f);
        const auto& g=projected.field;
        check(std::abs(g.dipole1(0,0)-.07)<1.e-12 && std::abs(g.dipole1(1,1)-.07)<1.e-12 &&
            std::abs(g.dipole1(2,2))<1.e-12 && std::abs(g.cubicCm(0,0))<1.e-12 &&
            std::abs(g.quarticCm(0,0)-3.)<1.e-10 && std::abs(g.quarticCm(5,5)-3.)<1.e-10 &&
            std::abs(g.quarticCm(0,5)-1.)<1.e-10 && std::abs(g.coriolis[0](0,1)-1.)<1.e-12,
            "Symmetry projection of transverse energy and vector dipole tensors.");
        compare(SymmetrizeLinearTriatomic(x,projected.modes,g).field,g);
        m.massesU[2]+=1.;
        try { SymmetrizeLinearTriatomic(x,m,f); }
        catch (const std::invalid_argument&) { return; }
        throw std::runtime_error("Symmetrized non-equivalent isotopic ends.");
    }
}

void RunIsotopicFieldTests()
{
    const auto ref=model();
    const auto& m=ref.modes;
    const auto& f=ref.field;
    const double r=2.2;
    VectorXd x=VectorXd::Zero(9);
    x[2]=-r;
    x[8]=r;
    symmetrize(x,ref);
    const auto same=ReweightLinearTriatomic(x,m,f,m.massesU);
    compare(same.field,f);
    check(same.modes.modes.isApprox(m.modes,1.e-10) &&
        same.modes.axes.col(0).isApprox(Vector3d::UnitZ(),1.e-12) &&
        std::abs(same.field.coriolis[0](0,1)-1.)<1.e-12,
        "Reconstructing linear triatomic modes and angular momentum.");
    const auto central=ReweightLinearTriatomic(x,m,f,Vector3d(16.,13.,16.));
    const double ratio=std::sqrt((1./16.+2./13.)/(1./16.+2./12.));
    const auto& w=central.field.frequenciesCm;
    check(std::abs(w[0]-650.*ratio)<1.e-9 && std::abs(w[1]-w[0])<1.e-9 &&
        std::abs(w[2]-1400.)<1.e-9 && std::abs(w[3]-2200.*ratio)<1.e-9 &&
        std::abs(central.field.cubicCm(0,2)-40.*ratio)<1.e-9 &&
        std::abs(central.field.quarticCm(15,15)-22.*ratio*ratio)<1.e-9 &&
        central.modes.rotationalCm.isApprox(same.modes.rotationalCm,1.e-12),
        "Central-atom isotope shift and oscillator prefactors.");
    const auto heavy=ReweightLinearTriatomic(x,m,f,Vector3d(16.,12.,18.));
    check(heavy.modes.rotationalCm[1]<same.modes.rotationalCm[1] &&
        heavy.modes.intensitiesKmPerMol[2]>1.e-6 && heavy.modes.centerBohr[2]>0.,
        "End substitution mixes stretches and changes the moment of inertia.");
    asymmetricBend(ref,heavy,r);
    compare(ReweightLinearTriatomic(x,heavy.modes,heavy.field,m.massesU).field,f);
    for (int i=0;i<4;++i) {
        auto bad=f;
        auto masses=m.massesU;
        auto xyz=x;
        if (i==0) masses[1]=0.;
        if (i==1) xyz[0]=.01;
        if (i==2) bad.modes={0,1,2};
        if (i==3) bad.dipole2(0,1)=.1;
        try { ReweightLinearTriatomic(xyz,m,bad,masses); }
        catch (const std::invalid_argument&) { continue; }
        throw std::runtime_error("Invalid isotope transformation accepted.");
    }
}
