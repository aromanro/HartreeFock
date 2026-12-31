#include "LinearRovibrational.h"
#include "CoupledLinear.h"
#include "Constants.h"
#include <Eigen/Geometry>
#include <cmath>
#include <stdexcept>

namespace {
    using namespace HartreeFock;

    void require(bool ok,const char* message)
    {
        if (!ok) throw std::runtime_error(message);
    }

    // Synthetic equal-mass triatomic. The radial stretch has unit
    // inertial projection and the other stretch couples to the bend.
    struct Example {
        NormalModes m;
        AnharmonicField f;
        Example()
        {
            m.rotor=Rotor::Linear;
            m.rotationalCm<<0.,.5,.5;
            m.massesU=Eigen::Vector3d::Constant(14.);
            m.modes=Eigen::MatrixXd::Zero(9,4);
            for (int k=0;k<3;++k) {
                const int mode=k==0 ? 3 : k-1;
                m.modes(k,mode)=m.modes(k+6,mode)=1./std::sqrt(6.);
                m.modes(k+3,mode)=-2./std::sqrt(6.);
            }
            m.modes(0,2)=-std::sqrt(.5);
            m.modes(6,2)=std::sqrt(.5);
            m.frequenciesCm=f.frequenciesCm=Eigen::Vector4d(500.,500.,1270.,1900.);
            f.cubicCm.setZero(4,16);
            f.quarticCm.setZero(16,16);
            f.dipole1.setZero(3,4);
            f.dipole1(1,0)=f.dipole1(2,1)=1.;
            f.dipole1(0,3)=2.;
            f.dipole2.setZero(3,16);
            f.dipole3.setZero(3,64);
            SetVibrationalAngularMomentum(f,m);
        }
    };

    void constants()
    {
        Example x;
        x.f.cubicCm(2,10)=-100.;
        const auto r=LinearRotorConstants(x.m,x.f);
        const double q=.5/500.*(1.+4.*500.*500./(1900.*1900.-500.*500.));
        const double alpha=50./std::pow(1270.,1.5)-1.5/1270.;
        require(std::abs(r.distortionD-.5/(1270.*1270.))<1.e-16 &&
                std::abs(r.doublingQ-q)<1.e-14 &&
                std::abs(r.alpha[2]-alpha)<1.e-14 &&
                std::abs(r.alpha[0]-.5*q)<1.e-14 &&
                std::abs(r.alpha[1]-.5*q)<1.e-14,"Linear rotor constants");
        x.m.modes.col(2)*=-1.;
        x.f.cubicCm(2,10)*=-1.;
        SetVibrationalAngularMomentum(x.f,x.m);
        require(LinearRotorConstants(x.m,x.f).alpha.isApprox(r.alpha,1.e-12),
                "Vibration-rotation constants depend on normal-mode phase");
    }

    void contours(bool degenerate)
    {
        Example x;
        // Removing the Watson term produces exactly degenerate 2-bend
        // levels. The Cartesian products do not have definite |l|.
        if (degenerate) x.f.rotationalCm.setZero();
        AnharmonicOptions o;
        o.method=AnharmonicMethod::VCI;
        o.basisQuanta=4;
        o.populatedQuanta=1;
        o.maxQuanta=2;
        constexpr double temperature=400.;
        const double kT=temperature*BoltzmannHartreePerK*Spectral::wavenumberPerHartree;
        const auto s=AnharmonicInfrared(x.f,o,temperature);
        const auto r=LinearRotorConstants(x.m,x.f);
        const double b0=r.equilibriumB-.5*r.alpha.sum(),b1=b0-r.alpha[0];
        double input=0.;
        for (const auto& t:s.lines) input+=t.weight;
        for (bool equivalent:{false,true}) {
            const auto lines=LinearRovibrationalBands(x.m,x.f,s,temperature,equivalent,6);
            bool hotParallelQ=false,hotDelta=false,hotSigma=false,oddCold=false;
            double output=0.,fractions[3]={};
            for (const auto& t:lines) {
                const int dj=t.upperJ-t.lowerJ;
                require(t.lowerJ>=t.lowerL && t.upperJ>=t.upperL && std::abs(dj)<=1 &&
                        t.lowerParity==(dj ? t.upperParity : -t.upperParity) &&
                        (t.upperL || t.upperParity==1) && (t.lowerL || t.lowerParity==1) &&
                        t.weight>0. && t.wavenumberCm>0.,"Linear hot-band selection rules");
                if (!t.lower) {
                    if (t.lowerJ%2) oddCold=true;
                    if (t.lowerJ==2 && t.upperL==1) {
                        fractions[dj+1]+=t.weight/(t.wavenumberCm*(-std::expm1(-t.wavenumberCm/kT)));
                        if (degenerate) {
                            // In this harmonic limit the initial and final
                            // VCI states have exactly 0 and 1 bend quanta.
                            const double jj=t.upperJ*(t.upperJ+1.),y=jj-1.;
                            const double expected=500.+b1*y-6.*b0+r.distortionD*(36.-y*y)
                                +(dj ? -.5 : .5)*r.doublingQ*jj;
                            require(std::abs(t.wavenumberCm-expected)<1.e-9,
                                    "State-specific rotation, centrifugal distortion or l doubling");
                        }
                    }
                } else if (t.lowerL==1) {
                    if (equivalent)
                        require(t.lowerParity==(t.lowerJ%2 ? 1 : -1),"Pi lower-state spin statistics");
                    if (t.upperL==1 && !dj) hotParallelQ=true;
                    if (t.upperL==2) hotDelta=true;
                    if (!t.upperL) hotSigma=true;
                }
                output+=t.weight;
            }
            require(std::abs(output-input)<1.e-11*input,"Linear hot bands lost integrated intensity");
            require(hotParallelQ && hotDelta && hotSigma && oddCold!=equivalent,"Missing hot branch or isotope rule");
            require(std::abs(fractions[0]/fractions[1]-.2)<1.e-10 &&
                    std::abs(fractions[2]/fractions[1]-.8)<1.e-10,"J=2 perpendicular Hoenl-London factors");
        }
        const auto cold=AnharmonicInfrared(x.f,o,0.);
        const auto lines=LinearRovibrationalBands(x.m,x.f,cold,0.);
        require(!lines.empty(),"Missing ground-state linear bands");
        for (const auto& t:lines)
            require(!t.lower && !t.lowerJ && t.upperJ==1 && t.upperParity==1,"Cold linear rotation");

        x.m.massesU[0]+=1.;
        bool rejected=false;
        try { LinearRovibrationalBands(x.m,x.f,s,temperature,true); }
        catch (const std::invalid_argument&) { rejected=true; }
        require(rejected,"Accepted inconsistent terminal masses");
    }

    void axialProjection() {
        // Unequal masses and bonds, atoms in H,N,C order. Use the
        // opposite phase for one bend and an interleaved field order.
        Example a;
        auto& m=a.m;
        auto& f=a.f;
        m.massesU<<1.,14.,12.;
        const Eigen::Vector3d coord(0.,4.2,2.);
        const Eigen::Vector3d root=m.massesU.cwiseSqrt();
        const Eigen::Vector3d centered=coord.array()-coord.dot(m.massesU)/m.massesU.sum();
        const Eigen::Vector3d radial=root.cwiseProduct(centered);
        const Eigen::Vector3d bend=root.cross(radial).normalized();
        const double b=Spectral::wavenumberPerHartree/(2.*radial.squaredNorm()*ElectronMassesPerU);
        m.rotationalCm<<0.,b,b;
        Eigen::VectorXd x=Eigen::VectorXd::Zero(9);
        m.modes.setZero();
        for (int i=0;i<3;++i) {
            x[3*i]=coord[i];
            m.modes(3*i+1,0)=bend[i];
            m.modes(3*i+2,1)=-bend[i];
            m.modes(3*i,2)=radial.normalized()[i];
            m.modes(3*i,3)=bend[i];
        }
        m.frequenciesCm<<701.,702.,2100.,3300.;
        f.modes={2,0,3,1};
        f.frequenciesCm<<2100.,701.,3300.,702.;
        f.dipole1.setZero();
        f.dipole1(0,0)=.7;
        f.dipole1(0,2)=.2;
        f.dipole1(1,1)=1.;
        f.dipole1(2,3)=-1.01;
        f.dipole1(0,3)=.004;
        f.cubicCm(1,5)=.3;
        f.cubicCm(2,10)=-4.;
        f.quarticCm(5,5)=8.;
        f.dipole2(0,5)=.2;
        f.dipole3(1,21)=.3;
        const auto model=SymmetrizeAxialTriatomic(m,f);
        const auto& g=model.field;
        require(g.frequenciesCm[1]==g.frequenciesCm[3] && model.modes.frequenciesCm[0]==g.frequenciesCm[1] &&
            std::abs(g.dipole1(1,1)+g.dipole1(2,3))<1.e-12 && std::abs(g.dipole1(0,3))<1.e-12 &&
            std::abs(g.dipole1(0,0)-.7)<1.e-12 && std::abs(g.dipole1(0,2)-.2)<1.e-12 &&
            std::abs(g.cubicCm(1,5))<1.e-12 && std::abs(g.cubicCm(2,10)+4.)<1.e-12 &&
            std::abs(g.quarticCm(5,5)-3.*g.quarticCm(5,15))<1.e-12 &&
            std::abs(g.dipole2(0,5)-g.dipole2(0,15))<1.e-12 &&
            std::abs(g.dipole3(1,21)+g.dipole3(2,63))<1.e-12,"Incorrect axial triatomic projection");
        AnharmonicOptions o;
        o.method=AnharmonicMethod::VCI;
        const auto s=AnharmonicInfrared(g,o,296.);
        CoupledRotation options;
        options.states=70;
        options.permanentDipole=Eigen::Vector3d::UnitX();
        const auto lines=CoupledLinearBands(model.modes,g,s,x,296.,false,options,4);
        bool q=false,odd=false;
        for (const auto& t:lines) if (!t.lower) {
            if (t.lowerJ==t.upperJ && t.upperL) q=true;
            if (t.lowerJ%2 && !t.upperL) odd=true;
        }
        require(q && odd,"Missing heteronuclear linear branches");
        f.higherPotential.push_back({{0,0,0,0,0},.1});
        bool rejected=false;
        try { SymmetrizeAxialTriatomic(m,f); }
        catch (const std::invalid_argument&) { rejected=true; }
        require(rejected,"Silently truncated high-order axial potential");
    }

    void coupled() {
        // The R(0) excited eigenvector is proportional to (1,10+sqrt(101)).
        // Its absolute dipole includes the signed permanent contribution.
        Eigen::Matrix2d b,mu;
        b<<2.,.5,.5,2.;
        mu<<1.,.1,.1,2.;
        const auto hf=detail::CoupledDiatomicBands(Eigen::Vector2d(0.,20.),b,mu,0.,0);
        const double ratio=10.+std::sqrt(101.),nu=4.+ratio;
        const double dipole=(1.+.1*ratio)/std::sqrt(1.+ratio*ratio);
        require(hf.size()==1 && std::abs(hf.front().wavenumberCm-nu)<1.e-12 &&
            std::abs(hf.front().weight*Spectral::wavenumberPerHartree/(2.*nu)-dipole*dipole)<1.e-12,
            "Coupled radial eigenvalue or transition amplitude");

        Example x;
        constexpr double B=.05;
        x.m.rotationalCm<<0.,B,B;
        SetVibrationalAngularMomentum(x.f,x.m);
        Eigen::VectorXd geometry=Eigen::VectorXd::Zero(9);
        geometry[6]=std::sqrt(Spectral::wavenumberPerHartree/(4.*14.*ElectronMassesPerU*B));
        geometry[0]=-geometry[6];
        AnharmonicOptions o;
        o.method=AnharmonicMethod::VCI;
        o.basisQuanta=4;
        o.maxQuanta=2;
        CoupledRotation options;
        options.states=70;
        options.jobs=1;
        const auto s=AnharmonicInfrared(x.f,o);
        auto bend=[&](bool coupling) {
            options.coriolis=coupling;
            const auto lines=CoupledLinearBands(x.m,x.f,s,geometry,0.,true,options);
            for (const auto& t:lines) if (t.upper==1 && t.upperL==1) return t;
            throw std::runtime_error("Missing coupled R(0) bend");
        };
        const auto on=bend(true),off=bend(false);
        // In the small-B limit only the stretch and stretch + two-bend
        // Sigma partners shift the J'=1 bending doublet's e component.
        // The first also interferes with the bare transverse R(0) dipole.
        const double z=std::sqrt(1900./500.),g=.5*(z+1./z),d=.5*(z-1./z);
        const double shift=-8.*B*B*(g*g/1400.+d*d/2400.);
        const double change=on.weight/off.weight*(off.wavenumberCm/on.wavenumberCm)-1.;
        require(std::abs((on.wavenumberCm-off.wavenumberCm)/shift-1.)<.003 &&
                std::abs(change/(8.*B*g/1400.)-1.)<.003,
                "Linear Coriolis energy or signed intensity response");
        options.coriolis=true;
        const auto warm=AnharmonicInfrared(x.f,o,350.);
        // With J=0 and spin-zero ends only the ground and symmetric
        // stretch remain in the thermal sum of the populated parents.
        const auto restricted=CoupledLinearBands(x.m,x.f,warm,geometry,350.,true,options,0);
        const double kT=350.*BoltzmannHartreePerK*Spectral::wavenumberPerHartree;
        const double expected=-std::expm1(-on.wavenumberCm/kT)/(1.+std::exp(-1270./kT));
        double ratioWarm=0.;
        for (const auto& t:restricted)
            if (!t.lower && t.upper==1) ratioWarm+=t.weight/on.weight;
        require(std::abs(ratioWarm-expected)<1.e-10,"Incorrect coupled linear thermal partition");
        for (bool equivalent:{false,true}) {
            const auto lines=CoupledLinearBands(x.m,x.f,warm,geometry,350.,equivalent,options,6);
            bool odd=false,q=false,delta=false;
            for (const auto& t:lines) {
                require(t.lowerJ>=t.lowerL && t.upperJ>=t.upperL &&
                    (t.lowerJ==t.upperJ ? -t.lowerParity : t.lowerParity)==t.upperParity &&
                    (t.lowerL || t.lowerParity==1) && (t.upperL || t.upperParity==1) &&
                    t.weight>0. && std::abs(t.phase)==1,"Bad coupled linear parity or intensity");
                if (!t.lower && t.lowerJ%2) odd=true;
                if (!t.lower && t.lowerJ==t.upperJ) q=true;
                if (t.lowerL==1 && t.upperL==2) delta=true;
            }
            require(odd!=equivalent && q && delta,"Coupled linear bend, hot band or spin selection");
        }
        x.m.axes.col(2)*=-1.;
        SetVibrationalAngularMomentum(x.f,x.m);
        const auto reversed=bend(true);
        require(std::abs(reversed.weight/on.weight-1.)<1.e-10 &&
                std::abs(reversed.wavenumberCm-on.wavenumberCm)<1.e-9,
                "Linear response depends on principal-axis handedness");
    }
}

void RunLinearRovibrationalTests()
{
    constants();
    contours(false);
    contours(true);
    coupled();
    axialProjection();
}
