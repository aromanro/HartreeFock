#include "Vibrations.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    using Eigen::Vector3d;
    using Eigen::Matrix3d;
    using Complex=std::complex<double>;
    using Ladder=std::vector<MultipoleLevel>;

    void require(bool test,const char* message) {
        if (!test) throw std::runtime_error(message);
    }

    template<class F> void reject(F run) {
        try { run(); }
        catch (const std::invalid_argument&) { return; }
        throw std::runtime_error("Invalid rotor or multipole accepted.");
    }

    int number(int j,int sublevel,bool linear) { return linear ? j : j*j+sublevel; }

    Complex amplitude(const MultipoleLevel& level,int j,int sublevel) {
        for (const auto& t:level.jumps)
            if (t.J==j && t.sublevel==sublevel) return t.amplitude;
        return {};
    }

    void checkLadder(const Ladder& levels,int rank,int last,bool linear=false,int l=0) {
        require(int(levels.size())==(linear ? last+1 : (last+1)*(last+1)),
            "Incorrect multipole source count.");
        if (l) require(levels[0].jumps.empty(),"Occupied J=0 in a perpendicular bend.");
        bool tail=false;
        for (int i=l;i<int(levels.size());++i) {
            const auto& level=levels[i];
            require(number(level.J,level.sublevel,linear)==i,"Incorrect multipole index.");
            double sum=0.;
            for (const auto& t:level.jumps) {
                const int d=t.J-level.J;
                require(std::abs(d)<=rank && t.J+level.J>=rank && t.J>=l &&
                    (linear ? t.sublevel==l : (t.sublevel>=0 && t.sublevel<=2*t.J)) &&
                    t.probability>0. && std::abs(t.probability-std::norm(t.amplitude))<1.e-13,
                    "Invalid multipole strength or angular momentum.");
                sum+=t.probability;
                if (t.J>last) {
                    if (t.J==last+rank) tail=true;
                    continue;
                }
                const auto& other=levels[number(t.J,t.sublevel,linear)];
                const Complex back=amplitude(other,level.J,level.sublevel);
                const double factor=(d%2 ? -1. : 1.)*std::sqrt((2.*level.J+1.)/(2.*t.J+1.));
                require(std::abs(back-factor*std::conj(t.amplitude))<2.e-12 &&
                    std::abs(t.gapCm-(other.energyCm-level.energyCm))<1.e-8,
                    "Broken multipole reciprocity or energy gap.");
            }
            require(std::abs(sum-1.)<2.e-12,"Multipole probabilities do not sum to one.");
        }
        require(tail,"Missing highest multipole target J.");
    }

    // Laboratory z component of a unit vector. The common sqrt(g/g')
    // factor cancels between a two-step path and the direct quadrupole.
    double vectorCG(int j,int m,int d) {
        const double g=2.*j+1.;
        if (d==1) return std::sqrt(((j+1.)*(j+1.)-m*m)/((j+1.)*g));
        if (!j) return 0.;
        if (!d) return m/std::sqrt(j*(j+1.));
        return -std::sqrt((j*j-m*m)/(j*g));
    }

    // At low J the unreduced factorial formula is safe. Use it for an
    // explicit magnetic sum independent of the closed recoupling formulas.
    double rankTwo(int j,int m,int p,int step) {
        const int u=j+step, v=m+p;
        if (j+u<2 || std::abs(v)>u) return 0.;
        const auto f=[](int n) {
            double x=1.;
            for (int k=2;k<=n;++k) x*=k;
            return x;
        };
        const double scale=(2.*u+1.)*f(2+step)*f(2-step)*f(j+u-2)/f(j+u+3);
        const double norm=f(j+m)*f(j-m)*f(2+p)*f(2-p)*f(u+v)*f(u-v);
        double sum=0.;
        for (int k=0;k<=4;++k) {
            const int a=2-step-k,b=j-m-k,c=2+p-k,d=u-2+m+k,e=step-p+k;
            if ((std::min)({a,b,c,d,e})<0) continue;
            sum+=(k%2 ? -1. : 1.)/(f(k)*f(a)*f(b)*f(c)*f(d)*f(e));
        }
        return std::sqrt(scale*norm)*sum;
    }

    void transfer() {
        for (int j=0;j<=8;++j) for (int d=-1;d<=1;++d) {
            const int u=j+d, limit=(std::min)(j,u);
            if (limit<0) continue;
            for (int step=0;step<=2;++step) {
                if (step<2) require(std::abs(MultipoleRecoupling(j,u,step,1)-DipoleRecoupling(j,u,step))<1.e-12,
                    "Dipole recoupling differs from the original magnetic sum.");
                double sum=0.;
                for (int m=-limit;m<=limit;++m) for (int p=-2;p<=2;++p) {
                    if (std::abs(m+p)>limit+step) continue;
                    sum+=vectorCG(j,m,d)*vectorCG(j+step,m+p,d)*
                        rankTwo(j,m,p,step)*rankTwo(u,m,p,step);
                }
                const double a=2.*j+1., b=2.*u+1., c=a+2.*step, e=b+2.*step;
                sum*=3./std::sqrt(b*e)*std::pow(a*b/(c*e),.25);
                require(std::abs(MultipoleRecoupling(j,u,step,2)-sum)<1.e-12,
                    "Quadrupole recoupling differs from magnetic sum.");
            }
        }
    }

    // For a unit vector n the uniaxial quadrupole has Qzz=(3 nz^2-1)/2.
    // Insert a complete set of intermediate dipole states at M=J. The
    // identity probes every body component and their relative phases,
    // including the elastic channel and interference of different paths.
    void checkTensorProduct(const Ladder& dipole,const Ladder& quadrupole,int last) {
        for (int j=0;j<=last;++j) for (int k=0;k<=2*j;++k) {
            const int i=j*j+k;
            std::vector<Complex> product((last+3)*(last+3));
            product[i]=-.5;
            for (const auto& a:dipole[i].jumps) {
                if (a.J<j) continue;
                const auto first=a.amplitude*vectorCG(j,j,a.J-j);
                for (const auto& b:dipole[a.J*a.J+a.sublevel].jumps) {
                    if (b.J<j) continue;
                    product[b.J*b.J+b.sublevel]+=1.5*first*b.amplitude*vectorCG(a.J,j,b.J-a.J);
                }
            }
            const double cg[]={std::sqrt(j*(2.*j-1.)/((j+1.)*(2.*j+3.))),
                std::sqrt(3.*j/((j+1.)*(j+2.))), std::sqrt(12./((2.*j+3.)*(2.*j+4.)))};
            for (int u=j;u<=j+2;++u) for (int a=0;a<=2*u;++a)
                require(std::abs(product[u*u+a]-cg[u-j]*amplitude(quadrupole[i],u,a))<3.e-12,
                    "Rotor quadrupole differs from a pair of dipole transitions.");
        }
    }

    void top(Rotor kind,const Vector3d& abc,int exchangeAxis=-1) {
        NormalModes m;
        m.rotor=kind;
        m.exchangeAxis=exchangeAxis;
        m.rotationalCm=abc;
        const Vector3d mu=Vector3d(2.,-3.,4.).normalized();
        const Matrix3d q=.5*(3.*mu*mu.transpose()-Matrix3d::Identity());
        constexpr int last=6;
        const auto dipole=MultipoleLadder(m,mu,q,1,last+1);
        const auto quad=MultipoleLadder(m,mu,q,2,last);
        checkLadder(dipole,1,last+1);
        checkLadder(quad,2,last);
        checkTensorProduct(dipole,quad,last);

        m.frequenciesCm=Eigen::VectorXd::Constant(1,10000.);
        m.intensities=Eigen::VectorXd::Constant(1,4.);
        m.dipoleDerivatives=2.*mu;
        RotorModel model;
        model.maxLowerJ=last;
        const auto optical=RotationalBands(m,296.,nullptr,1.,1.,IRIntensityUnit::Relative,model);
        for (const auto& t:optical) {
            const auto& source=dipole[t.lowerJ*t.lowerJ+t.lowerSublevel];
            const auto& target=dipole[t.upperJ*t.upperJ+t.upperSublevel];
            require(t.exchangeParity==source.exchangeParity &&
                std::abs(t.opticalAmplitude-amplitude(source,t.upperJ,t.upperSublevel))<2.e-12 &&
                std::abs(t.wavenumberCm-10000.-target.energyCm+source.energyCm)<1.e-9,
                "Multipole and optical line labels or phases disagree.");
        }
    }

    void linear() {
        NormalModes m;
        m.rotor=Rotor::Linear;
        m.rotationalCm<<0.,.5,.5;
        const Vector3d mu(-2.,0.,0.);
        const Matrix3d q=Vector3d(2.,-1.,-1.).asDiagonal();
        for (int l:{0,1,2,5}) {
            constexpr int last=2050;
            const auto dipole=MultipoleLadder(m,mu,q,1,last,nullptr,l);
            const auto quad=MultipoleLadder(m,mu,q,2,last,nullptr,l);
            checkLadder(dipole,1,last,true,l);
            checkLadder(quad,2,last,true,l);
            for (int j=l;j<=last;++j) {
                require(dipole[j].energyCm==.5*(j*(j+1.)-l*l) &&
                    dipole[j].exchangeParity==(j%2 ? -1 : 1) &&
                    std::abs(amplitude(dipole[j],j+1,l)+vectorCG(j,l,1))<1.e-12,
                    "Incorrect linear rotor energy, parity or dipole sign.");
                if (j) {
                    const double elastic=(3.*l*l-j*(j+1.))/std::sqrt(j*(j+1.)*(2.*j-1.)*(2.*j+3.));
                    require(std::abs(amplitude(quad[j],j,l)-elastic)<1.e-12,"Incorrect elastic quadrupole.");
                }
            }
        }
    }

    void water() {
        NormalModes m;
        m.rotor=Rotor::Asymmetric;
        m.rotationalCm<<27.,14.,9.;
        m.exchangeAxis=1;
        // The normalized quadrupole ladder is independent of overall scale.
        // Squaring these entries before scaling would underflow or overflow.
        const Matrix3d q=Vector3d(2.,-1.,-1.).asDiagonal();
        for (double scale:{1.e-200,1.e200})
            checkLadder(MultipoleLadder(m,Vector3d::Zero(),scale*q,2,4),2,4);
        for (int axis:{0,1}) {
            const auto previous=WaterDipoleLadder(m.rotationalCm,axis,20);
            const auto general=MultipoleLadder(m,Vector3d::Unit(axis),Matrix3d::Zero(),1,20);
            const Complex phase=axis ? Complex(1.,0.) : Complex(0.,1.);
            for (std::size_t i=0;i<previous.size();++i) {
                require(previous[i].energyCm==general[i].energyCm,"Inconsistent water level ordering.");
                for (const auto& t:previous[i].jumps) {
                    const int sublevel=t.J+t.Ka-t.Kc;
                    require(std::abs(phase*t.amplitude-amplitude(general[i],t.J,sublevel))<2.e-12,
                        "General dipole phase disagrees with the water ladder.");
                }
            }
        }
    }
}

void RunMultipoleRotorTests() {
    transfer();
    linear();
    water();
    top(Rotor::Asymmetric,Vector3d(27.,14.,9.),1);
    top(Rotor::Asymmetric,Vector3d(27.,14.,9.),2);
    top(Rotor::Asymmetric,Vector3d(27.,14.,9.));
    top(Rotor::Prolate,Vector3d(12.,4.,4.));
    top(Rotor::Oblate,Vector3d(12.,12.,4.));
    top(Rotor::Spherical,Vector3d(5.,5.,5.));
    NormalModes m;
    m.rotor=Rotor::Spherical;
    m.rotationalCm.setOnes();
    const Matrix3d q=Vector3d(2.,-1.,-1.).asDiagonal();
    const auto large=MultipoleLadder(m,Vector3d::Zero(),q,2,99);
    checkLadder(large,2,99);
    const auto zero=MultipoleLadder(m,Vector3d::Zero(),q,1,1);
    require(zero.size()==4 && zero[1].energyCm==2. && zero[1].jumps.empty(),
        "Zero dipole must preserve energies and have no transitions.");
    reject([&]{ MultipoleLadder(m,Vector3d::Zero(),q,2,100); });
    reject([&]{ MultipoleLadder(m,Vector3d::Zero(),q,3,1); });
    reject([&]{ MultipoleLadder(m,Vector3d::Zero(),q,1,1,nullptr,1); });
    reject([]{ MultipoleRecoupling(1,2,3,2); });
    std::atomic_bool stop{true};
    try { MultipoleLadder(m,Vector3d::Zero(),q,2,3,&stop); }
    catch (const std::runtime_error&) { return; }
    throw std::runtime_error("Multipole ladder ignored cancellation.");
}
