#include "LinearRovibrational.h"
#include "Constants.h"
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
}

void RunLinearRovibrationalTests()
{
    constants();
    contours(false);
    contours(true);
}
