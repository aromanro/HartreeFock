#include "Anharmonic.h"
#include "Constants.h"
#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    constexpr double cm=Spectral::wavenumberPerHartree;

    void require(bool test,const char* message)
    {
        if (!test) throw std::runtime_error(message);
    }

    AnharmonicField field(std::initializer_list<double> frequencies)
    {
        const int n=int(frequencies.size());
        AnharmonicField f;
        f.frequenciesCm=Eigen::Map<const Eigen::VectorXd>(frequencies.begin(),n);
        for (int i=0;i<n;++i) f.modes.push_back(i);
        f.cubicCm.setZero(n,n*n);
        f.quarticCm.setZero(n*n,n*n);
        f.dipole1.setZero(3,n);
        f.dipole2.setZero(3,n*n);
        f.dipole3.setZero(3,n*n*n);
        return f;
    }

    const AnharmonicLine& line(const AnharmonicSpectrum& s,int l,int u)
    {
        const auto it=std::find_if(s.lines.begin(),s.lines.end(),[&](const auto& t){
            return t.lower==l && t.upper==u;
        });
        if (it==s.lines.end()) throw std::runtime_error("Missing anharmonic IR transition");
        require(std::abs(it->wavenumberCm-(s.levels.at(u).energyCm-s.levels.at(l).energyCm))<1.e-9,
            "IR transition frequency disagrees with the vibrational levels");
        return *it;
    }

    void harmonicAndThermal()
    {
        constexpr double w=1000.;
        auto f=field({w});
        f.dipole1(0,0)=1.;
        const double temperature=w/(cm*BoltzmannHartreePerK*std::log(2.));
        for (auto method:{AnharmonicMethod::VPT2,AnharmonicMethod::VCI}) {
            AnharmonicOptions o;
            o.method=method;
            const auto cold=AnharmonicInfrared(f,o);
            require(cold.lines.size()==1 && cold.levels[0].population==1. &&
                std::abs(line(cold,0,1).weight-w/cm)<1.e-12,
                "Harmonic limit of the cold anharmonic spectrum");

            // exp(-w/kT)=1/2, so the two populated states have probabilities
            // 2/3 and 1/3. The 1 -> 2 matrix element squared is twice as large.
            const auto warm=AnharmonicInfrared(f,o,temperature);
            require(std::abs(warm.levels[0].population-2./3.)<1.e-12 &&
                std::abs(warm.levels[1].population-1./3.)<1.e-12 && warm.levels[2].population==0. &&
                warm.omittedPopulation>0. && warm.omittedPopulation<1.,
                "Thermal lower-state cutoff or populations");
            require(std::abs(line(warm,0,1).weight-w/(3.*cm))<1.e-12 &&
                std::abs(line(warm,1,2).weight-w/(3.*cm))<1.e-12,
                "Hot-band absorption or stimulated emission correction");
        }
    }

    void electricalAnharmonicity()
    {
        // mu=(q1+.4 q1^3/6, .6 q1^2/2, .8 q1 q2), with no mechanical mixing.
        auto f=field({900.,1330.});
        f.dipole1(0,0)=1.;
        f.dipole2(1,0)=.6;
        f.dipole2(2,1)=f.dipole2(2,2)=.8;
        f.dipole3(0,0)=.4;
        for (auto method:{AnharmonicMethod::VPT2,AnharmonicMethod::VCI}) {
            AnharmonicOptions o;
            o.method=method;
            o.maxQuanta=3;
            const auto s=AnharmonicInfrared(f,o);
            auto check=[&](int a,int b,int axis,double moment) {
                for (int i=0;i<int(s.levels.size());++i) if (s.levels[i].quanta==std::vector<int>{a,b}) {
                    const auto& t=line(s,0,i);
                    require(std::abs(t.wavenumberCm-900.*a-1330.*b)<1.e-9 &&
                        std::abs(std::abs(t.dipole[axis])-moment)<1.e-10 &&
                        std::abs(t.weight-2.*t.wavenumberCm/cm*moment*moment)<1.e-12,
                        "Incorrect dipole derivative factorial, component or IR strength");
                    return;
                }
                throw std::runtime_error("Missing harmonic product state");
            };
            check(1,0,0,1.1/std::sqrt(2.));
            check(2,0,1,.3/std::sqrt(2.));
            check(1,1,2,.4);
            check(3,0,0,.4*std::sqrt(3.)/12.);
        }
    }

    void oneMode()
    {
        // Dimensionless q=(a+a^dagger)/sqrt(2). For c q^3 + d q^4 the
        // q^3 sum over n +/- 1,3 and the q^4 expectation have closed forms.
        constexpr double w=1100., c=60., d=3.;
        auto f=field({w});
        f.cubicCm(0,0)=6.*c;
        f.quarticCm(0,0)=24.*d;
        f.dipole1(0,0)=1.;
        AnharmonicOptions o;
        o.maxQuanta=3;
        o.basisQuanta=6;
        const auto s=AnharmonicInfrared(f,o);
        for (int n=0;n<=3;++n) {
            const double expected=w*(n+.5)+.75*d*(2*n*n+2*n+1)-c*c*(30*n*n+30*n+11)/(8.*w);
            require(std::abs(s.levels.at(n).energyCm-expected)<1.e-9,"Cubic and quartic VPT2 energies");
        }
        // Normalized Rayleigh-Schrodinger states through second order,
        // retaining c, c^2 and d in the transition amplitudes.
        const double a=c/w;
        require(std::abs(line(s,0,1).dipole.norm()-(1.+2.75*a*a-1.5*d/w)/std::sqrt(2.))<1.e-10 &&
            std::abs(line(s,0,2).dipole.norm()-a/std::sqrt(2.))<1.e-10 &&
            std::abs(line(s,0,3).dipole.norm()-(1.125*a*a+.75*d/w)/std::sqrt(3.))<1.e-10,
            "VPT2 transition moments from mechanical anharmonicity");
        // Opposite electrical and mechanical contributions must cancel
        // before squaring the transition moment.
        f.dipole2(0,0)=-2.*a;
        const auto dark=AnharmonicInfrared(f,o);
        for (const auto& t:dark.lines)
            if (t.lower==0 && t.upper==2) require(t.weight<1.e-24,"Overtone interference lost the dipole sign");
        f.dipole2(0,0)=0.;

        // Independent NumPy reference: form q^3 and q^4 in a 25-state
        // oscillator, then diagonalize the leading 7x7 and 17x17 blocks.
        // Projecting q before taking powers would give incorrect edge terms.
        o.method=AnharmonicMethod::VCI;
        const auto small=AnharmonicInfrared(f,o);
        o.basisQuanta=16;
        const auto large=AnharmonicInfrared(f,o);
        require(small.levels.size()==7 && large.levels.size()==17 &&
            std::abs(small.levels[2].energyCm-2702.287701877079)<1.e-7 &&
            std::abs(large.levels[0].energyCm-547.7791939930034)<1.e-7 &&
            std::abs(large.levels[2].energyCm-2702.0026404081104)<1.e-7 &&
            std::abs(line(large,0,2).dipole.norm()-.03906255702185)<1.e-9,
            "Quartic VCI basis convergence or variational dipole");
    }

    void threeModeCombination()
    {
        // g q1 q2 q3, mu=q3+d q1 q2. The combination moment receives
        // opposite contributions via |001> and the external state |111>.
        constexpr double g=24., d=.08, sum=720.+1090.+1570., gap=720.+1090.-1570.;
        auto f=field({720.,1090.,1570.});
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) if(i!=j)
            f.cubicCm(i,3*j+(3-i-j))=g;
        f.dipole1(0,2)=1.;
        f.dipole2(0,1)=f.dipole2(0,3)=d;
        AnharmonicOptions o;
        o.basisQuanta=2;
        const auto s=AnharmonicInfrared(f,o);
        const double fundamental=1570.-g*g/8.*(1./gap+1./sum);
        const double combination=.5*d+.25*g*(1./gap-1./sum);
        // |002> etc. require up to five quanta for the energy sum.
        o.basisQuanta=5;
        const auto larger=AnharmonicInfrared(f,o);
        const auto overtone=std::find_if(larger.levels.begin(),larger.levels.end(),
            [&](const auto& l){return l.quanta==s.levels.back().quanta;});
        require(std::abs(line(s,0,4).wavenumberCm-fundamental)<1.e-9 &&
            std::abs(line(s,0,5).dipole.norm()-combination)<1.e-11 &&
            std::abs(line(s,0,5).weight-line(larger,0,5).weight)<1.e-14 &&
            overtone!=larger.levels.end() && std::abs(s.levels.back().energyCm-overtone->energyCm)<1.e-8,
            "Three-mode cubic corrections, combination band or virtual-state truncation");
    }

    void resonances()
    {
        for (double detuning:{0.,8.}) {
            // g q1^2 q2 couples |20> to |01> by g/2. Remove that pair
            // from each second-order diagonal sum and diagonalize the 2x2.
            const double w=900., h=2.*w+detuning, g=20., zpe=(w+h)/2.;
            auto f=field({w,h});
            f.cubicCm(0,1)=f.cubicCm(0,2)=f.cubicCm(1,0)=2.*g;
            f.dipole1(0,1)=1.;
            AnharmonicOptions o;
            o.basisQuanta=5;
            o.resonanceCm=detuning ? 10. : 0.;
            const auto s=AnharmonicInfrared(f,o);
            const double a=zpe+2.*w-g*g*(25./(8.*h)+1.5/(2.*w+h));
            const double b=zpe+h-g*g*(1./(8.*h)+.5/(2.*w+h));
            const double split=std::hypot(a-b,g);
            require(s.resonantPairs>0 &&
                std::abs(s.levels.at(2).energyCm-(a+b-split)/2.)<1.e-8 &&
                std::abs(s.levels.at(3).energyCm-(a+b+split)/2.)<1.e-8,
                "Missing or double-counted Fermi resonance");
            const auto& low=line(s,0,2);
            const auto& high=line(s,0,3);
            require(low.dipole.norm()>.2 && high.dipole.norm()>.2 &&
                std::abs(low.dipole.squaredNorm()+high.dipole.squaredNorm()-.5)<.01 &&
                std::abs(s.levels[2].character-.5*(1.+std::abs(a-b)/split))<1.e-9,
                "Fermi mixing did not redistribute the fundamental intensity");
        }

        // Darling-Dennison resonance: 8 q1^2 q2^2 splits |20>, |02> by
        // 8 cm^-1. Only |20> carries a direct overtone moment.
        auto f=field({1000.,1000.});
        for (int i=0;i<4;++i) for (int j=0;j<4;++j)
            if (i/2+i%2+j/2+j%2==2) f.quarticCm(i,j)=32.;
        f.dipole2(0,0)=2.;
        const auto s=AnharmonicInfrared(f);
        require(std::abs(line(s,0,3).wavenumberCm-2004.)<1.e-9 &&
            std::abs(line(s,0,4).wavenumberCm-2012.)<1.e-9 &&
            std::abs(line(s,0,3).dipole.norm()-.5)<1.e-10 &&
            std::abs(line(s,0,4).dipole.norm()-.5)<1.e-10,
            "Quartic resonance splitting or intensity borrowing");

        // The partner of a 3:1 resonance can be two shells above the final
        // state. Warn about |01> <-> |30> until both fit in the basis.
        auto triple=field({600.,1800.});
        for (int i:{1,2,4,8}) triple.quarticCm(i/4,i%4)=12.;
        AnharmonicOptions o;
        o.maxQuanta=o.basisQuanta=1;
        o.populatedQuanta=0;
        require(AnharmonicInfrared(triple,o).boundaryResonances==1,"Missed a truncated 3:1 resonance");
        o.basisQuanta=3;
        const auto mixed=AnharmonicInfrared(triple,o);
        require(!mixed.boundaryResonances && mixed.resonantPairs==1,"Incomplete 3:1 resonance block");

        // A 2:1 interaction can connect a requested fundamental to a
        // truncated 3:1 pair. |001> <-> |020> <-> |310> <-> |600>.
        auto chain=field({500.,1500.,3000.});
        for (int i:{1,3,9,27}) chain.quarticCm(i/9,i%9)=12.;
        require(!AnharmonicInfrared(chain,o).boundaryResonances,"Unrelated high-lying resonance warning");
        chain.cubicCm(1,5)=chain.cubicCm(1,7)=chain.cubicCm(2,4)=20.;
        require(AnharmonicInfrared(chain,o).boundaryResonances==1,"Missed a truncated resonance chain");
        o.basisQuanta=4;
        require(AnharmonicInfrared(chain,o).boundaryResonances==1,"Missed a second 3:1 link");
        o.basisQuanta=6;
        require(!AnharmonicInfrared(chain,o).boundaryResonances,"Spurious truncated resonance chain");

        // Both +2 and +4 quanta fall within this broad window.
        auto soft=field({25.});
        soft.quarticCm(0,0)=1.;
        o.basisQuanta=1;
        require(AnharmonicInfrared(soft,o).boundaryResonances==4,"Missed soft-mode quartic couplings");
    }

    void angularMomentum()
    {
        auto f=field({1000.,1000.});
        NormalModes m;
        m.rotor=Rotor::Asymmetric;
        m.frequenciesCm=f.frequenciesCm;
        m.rotationalCm << 9.,7.,5.;
        m.modes=Eigen::MatrixXd::Identity(9,2);
        SetVibrationalAngularMomentum(f,m);
        require(std::abs(std::abs(f.coriolis[2](0,1))-1.)<1.e-12 &&
            (f.coriolis[2]+f.coriolis[2].transpose()).norm()<1.e-12,"Incorrect vibrational angular momentum");
        // A degenerate two-dimensional oscillator has |l|=1 at n=1 and
        // |l|=0,2 at n=2. The scalar Watson offset cancels in the spacings.
        for (auto method:{AnharmonicMethod::VPT2,AnharmonicMethod::VCI}) {
            AnharmonicOptions o;
            o.method=method;
            const auto s=AnharmonicInfrared(f,o);
            const double origin=s.levels.at(0).energyCm;
            const double expected[]={0.,1005.,1005.,2000.,2020.,2020.};
            for (int i=0;i<6;++i)
                require(std::abs(s.levels.at(i).energyCm-origin-expected[i])<1.e-8,
                    "Incorrect B_z l_z^2 contribution to anharmonic levels");
        }
    }

    void validation()
    {
        auto reject=[](const AnharmonicField& f,AnharmonicOptions o,double t=0.,const std::atomic_bool* stop=nullptr) {
            try { AnharmonicInfrared(f,o,t,stop); }
            catch (const std::invalid_argument&) { return; }
            catch (const std::length_error&) { return; }
            catch (const std::runtime_error&) { return; }
            throw std::runtime_error("Invalid or cancelled anharmonic calculation succeeded");
        };
        auto f=field({800.,1200.});
        reject(f,{},-1.);
        std::atomic_bool stop{true};
        reject(f,{},0.,&stop);
        AnharmonicOptions o;
        o.maxQuanta=o.populatedQuanta;
        reject(f,o);
        o={};
        o.resonanceCm=std::numeric_limits<double>::quiet_NaN();
        reject(f,o);
        o={};
        o.basisQuanta=6;
        reject(field({500.,600.,700.,800.,900.,1000.,1100.,1200.}),o);
        reject(field({800.,0.}),{});
        f.modes={2,2};
        reject(f,{});
        f.modes={0,1};
        f.quarticCm(2,0)=4.;
        reject(f,{});
        f.quarticCm.setZero();
        f.dipole2(1,2)=.2;
        reject(f,{});
        f.dipole2.setZero();
        f.dipole3(0,0)=std::numeric_limits<double>::infinity();
        reject(f,{});
        f.dipole3.setZero();
        f.cubicCm.resize(2,3);
        reject(f,{});
    }
}

void runAnharmonicTests()
{
    harmonicAndThermal();
    electricalAnharmonicity();
    oneMode();
    threeModeCombination();
    resonances();
    angularMomentum();
    validation();
}
