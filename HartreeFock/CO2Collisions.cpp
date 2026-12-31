#include "CO2Collisions.h"
#include "Constants.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <tuple>

namespace HartreeFock {
namespace {
    using Stop=const std::atomic_bool*;
    void check(Stop stop) {
        if(stop && *stop) throw std::runtime_error("CO2 collision calculation cancelled.");
    }
    // Project TDHF dispersion and finite-field all-electron MP2 quadrupole
    // (ea0^2, sum of q r^2 P2), both spherical aug-cc-pVTZ at the MP2 minimum.
    constexpr double c6=142.53282220188652, theta=-3.0743574600459542;
    constexpr double reducedMass=.5*44.0095*1822.888486209;
    constexpr double kB=1.380649e-23/4.3597447222060e-18;
    constexpr double cmPerHartree=219474.63136320;

    // Gauss-Legendre on [0,1] for relative speed and impact area.
    std::vector<std::pair<double,double>> quadrature(int n) {
        std::vector<std::pair<double,double>> rule;
        for(int i=1;i<=n;++i) {
            double x=std::cos(std::numbers::pi*(i-.25)/(n+.5)),d=0.;
            for(int k=0;k<16;++k) {
                double a=1.,b=x;
                for(int l=2;l<=n;++l) {
                    const double v=((2*l-1)*x*b-(l-1)*a)/l;
                    a=b;
                    b=v;
                }
                d=n*(x*b-a)/(x*x-1.);
                x-=b/d;
                if(std::abs(b/d)<3.e-16) break;
            }
            rule.emplace_back(.5*(1+x),1./((1.-x*x)*d*d));
        }
        return rule;
    }

    // Straight-line Fourier power for rank 4. In units t=b/v the
    // transform of C_4m(Rhat)/R^5 has modulus 2*x^4*K_m(x)/sqrt[(4-m)!(4+m)!].
    // This follows by differentiating the transform 2 K0(x) of 1/R.
    // Tabulation is independent of the molecule and of observed spectra.
    double formFactor(double x) {
        constexpr int perUnit=256, end=28*perUnit;
        if(x>=28.) return 0.;
        static const auto table=[] {
            std::vector<double> data(end+1);
            data[0]=16./35.;
            for(int i=1;i<=end;++i) {
                const double x=double(i)/perUnit;
                const double k0=std::cyl_bessel_k(0.,x),k1=std::cyl_bessel_k(1.,x);
                const double k2=k0+2.*k1/x, k3=k1+4.*k2/x, k4=k2+6.*k3/x;
                const double xx=x*x, z=2.*xx*xx;
                data[i]=z*z*(k0*k0/576.+2.*(k1*k1/720.+k2*k2/1440.+k3*k3/5040.+k4*k4/40320.));
            }
            return data;
        }();
        const double u=x*perUnit;
        const int i=int(u);
        return std::lerp(table[i],table[i+1],u-i);
    }

    // Squared rank-2 rotor matrix elements for J -> J+2 and its reverse.
    double up(double j,double l) {
        const double a=j+1., b=j+2.;
        return 1.5*(a*a-l*l)*(b*b-l*l)/(a*b*(2*j+1.)*(2*j+3.));
    }
    double down(int j,int l) { return j<l+2 ? 0. : up(j-2,l)*(2*j-3.)/(2*j+1.); }
}

double CO2CollisionRates::width(int j,int u,int l,int v) const {
    return capture+.5*(rates.at(l).at(j).loss()+rates.at(v).at(u).loss());
}

double CO2CollisionRates::coupling(int j,int u,int l,int v) const {
    // Common quadrupolar jump on the two ends of the optical coherence.
    // Each link is bounded by the geometric mean of its two losses.
    const auto& a=rates.at(l);
    const auto& b=rates.at(v);
    return std::sqrt(std::sqrt(a.at(j).up*b.at(u).up*a.at(j+2).down*b.at(u+2).down));
}

void ValidateCO2CollisionTemperature(double T) {
    if(!(T>0. && T<=5000.))
        throw std::invalid_argument("J-dependent CO2 widths require a positive temperature up to 5000 K.");
    if(kB*T<1.e-10) throw std::invalid_argument("Temperature below CO2 collision model range.");
}

static CO2CollisionRates collisions(double T,double B,int maxJ,int maxL,Stop cancel,int order,
                                    const NitrogenPartner* nitrogen) {
    check(cancel);
    ValidateCO2CollisionTemperature(T);
    if(!(B>.1 && B<1.) || maxJ<0 || maxJ>2048 ||
       maxL<0 || maxL>32 || order<4 || order>160)
        throw std::invalid_argument("Check CO2 rotational constants and collision grid.");
    const double kT=kB*T, rotational=B/cmPerHartree;
    // Identical capture law to the original gas-cell model. A captured
    // trajectory destroys phase. Only glancing trajectories add transfer.
    const double mu=nitrogen ? 1822.888486209/(1./44.0095+1./28.006148) : reducedMass;
    const double speed=std::sqrt(2.*kT/mu);
    const double b2=3.*std::cbrt((nitrogen ? nitrogen->crossC6 : c6)/(4.*kT));
    const double qq=nitrogen ? std::abs(theta)*nitrogen->quadrupoleMagnitude : theta*theta;
    const double norm=std::tgamma(5./3.);
    const double atomicRate=std::numbers::pi*b2*speed*norm/std::tgamma(1.5);
    constexpr double bohr=5.29177210544e-11, atomicTime=2.4188843265864e-17;
    CO2CollisionRates result;
    result.capture=atomicRate*bohr*bohr*bohr/atomicTime*101325./(1.380649e-23*T)
        /(2.*std::numbers::pi*29979245800.);
    // Include a guard level on each ladder even at the last retained line.
    const int top=maxJ+2;
    result.rates.resize(maxL+1,std::vector<CO2Transfer>(top+1));
    struct Bath { int gap; double strength; };
    std::vector<Bath> bath;
    double partition=0.,elastic=0.;
    const double partnerB=nitrogen ? nitrogen->rotorBcm/cmPerHartree : rotational;
    const int limit=int(std::ceil(std::sqrt(40.*kT/partnerB)));
    // Spin-one 14N nuclei give 6 symmetric and 3 antisymmetric spin states.
    // The main CO2 perturber has spin-zero oxygens and only even J.
    for(int j=0;j<=limit;j+=nitrogen ? 1 : 2) {
        const double spin=nitrogen && j%2 ? .5 : 1.;
        const double w=spin*(2.*j+1.)*std::exp(-partnerB*j*(j+1.)/kT);
        partition+=w;
        bath.push_back({2*j+3,w*up(j,0)});
        if(j>=2) bath.push_back({1-2*j,w*down(j,0)});
        elastic+=w*(1.-up(j,0)-down(j,0));
    }
    bath.push_back({0,elastic});
    const auto rule=quadrature(order);
    std::vector<double> power(2*(limit+top)+8);
    for(const auto& [t,wt]:rule) {
        check(cancel);
        // speed ratio u; Maxwell collision measure proportional to
        // u^(7/3) exp(-u^2) du after weighting by the capture area.
        const double u=6.*t, velocity=speed*u, captureArea=b2/std::cbrt(u*u);
        const double weight=12.*wt*std::pow(u,7./3.)*std::exp(-u*u)/norm;
        for(const auto& [z,wz]:rule) {
            // z=b_capture^2/b^2 in (0,1). The orientation average of
            // V_QQ^2 is (14/5)*(Theta_A Theta_B)^2/R^10.
            const double b=std::sqrt(captureArea/z), scale=2.*rotational*b/velocity;
            const double amplitude=qq/(velocity*b*b*b*b);
            const double coefficient=2.8*amplitude*amplitude/partition;
            const double flux=result.capture*weight*wz/(z*z);
            if(!nitrogen)
                for(std::size_t k=0;k<power.size();++k) power[k]=formFactor(scale*k);
            for(int j=0;j<=top;++j) {
                double gain=0.,loss=0.;
                for(const auto& a:bath) {
                    // The single integer gap lookup is exact only for like rotors.
                    if(nitrogen) {
                        const double shift=(partnerB/rotational)*a.gap;
                        gain+=a.strength*formFactor(scale*std::abs(2*j+3+shift));
                        loss+=a.strength*formFactor(scale*std::abs(1-2*j+shift));
                    } else {
                        gain+=a.strength*power[std::abs(2*j+3+a.gap)];
                        loss+=a.strength*power[std::abs(1-2*j+a.gap)];
                    }
                }
                for(int l=0;l<=(std::min)(j,maxL);++l) {
                    auto& r=result.rates[l][j];
                    const double plus=coefficient*gain*up(j,l),minus=coefficient*loss*down(j,l);
                    // Independent-event approximation to saturate the Born
                    // probability, bounded by one encounter per trajectory.
                    const double sum=plus+minus;
                    if(sum==0.) continue;
                    const double factor=flux*(-std::expm1(-sum)/sum);
                    r.up+=factor*plus;
                    r.down+=factor*minus;
                }
            }
        }
    }
    // The straight path ignores changes in translational speed. Thin the
    // excess directional rate on each link to enforce thermal reversibility.
    for(int l=0;l<=maxL;++l) for(int j=l;j+2<=top;++j) {
        const double ratio=(2.*j+5.)/(2.*j+1.)*std::exp(-rotational*(4*j+6.)/kT);
        auto& a=result.rates[l][j].up;
        auto& b=result.rates[l][j+2].down;
        if(a>ratio*b) a=ratio*b;
        else if(ratio>0.) b=a/ratio;
    }
    return result;
}

CO2CollisionRates CO2SelfCollisions(double T,double B,int maxJ,int maxL,Stop cancel,int order) {
    return collisions(T,B,maxJ,maxL,cancel,order,nullptr);
}

NitrogenPartner CalculatedNitrogenPartner() {
    // Spherical MP2/aug-cc-pVTZ rigid rotor and |Theta|, TDHF cross dispersion.
    // Rebuild with examples/co2/n2.cpp. See examples/co2/bend-cell/n2.csv.
    return {1.9553318924357415,1.1714806673760827,102.90046334536851};
}

CO2CollisionRates CO2NitrogenCollisions(double T,double B,int maxJ,int maxL,NitrogenPartner n,
                                       Stop cancel,int order) {
    if(!(n.rotorBcm>1. && n.rotorBcm<3. && n.crossC6>0. && n.quadrupoleMagnitude>=0.
       && std::isfinite(n.crossC6) && std::isfinite(n.quadrupoleMagnitude)))
        throw std::invalid_argument("Check nitrogen collision parameters.");
    return collisions(T,B,maxJ,maxL,cancel,order,&n);
}

void AppendCO2Lines(std::vector<InfraredLine>& out,const std::vector<LinearRovibrationalLine>& lines,
    double mass,double fraction,double cutoff,const CO2CollisionRates* rates,bool mix,Stop cancel,
    const CO2CollisionRates* foreign,double x) {
    if(((mix || x) && !rates) || (x && !foreign) || !(x>=0. && x<=1.) ||
       !(mass>0. && fraction>0. && fraction<=1. && cutoff>=0.))
        throw std::invalid_argument("Check isotope and CO2 collision settings.");
    using Line=LinearRovibrationalLine;
    auto key=[](const Line& l) {
        return std::tuple(l.lower,l.upper,l.lowerL,l.upperL,l.lowerParity,l.upperParity,
                          l.upperJ-l.lowerJ,l.lowerJ%2);
    };
    std::vector<const Line*> selected;
    for(const auto& l:lines) {
        check(cancel);
        if(l.weight*IRKmPerMolFactor>=cutoff && l.weight>0.) selected.push_back(&l);
    }
    if(mix) std::sort(selected.begin(),selected.end(),[&](const Line* a,const Line* b) {
        if(key(*a)==key(*b)) return a->lowerJ<b->lowerJ;
        return key(*a)<key(*b);
    });
    const Line* prev=nullptr;
    for(const auto* line:selected) {
        check(cancel);
        const auto& t=*line;
        InfraredLine l{t.wavenumberCm,t.weight*IRKmPerMolFactor*fraction,mass};
        // Partial pressures multiply the two relaxation matrices separately.
        // In particular, average the couplings after taking the geometric means.
        auto average=[&](auto element) {
            const double value=element(*rates);
            return x ? std::lerp(value,element(*foreign),x) : value;
        };
        if(rates) l.selfHwhmCmPerAtm=average([&](const auto& r) {
            return r.width(t.lowerJ,t.upperJ,t.lowerL,t.upperL);
        });
        if(mix && prev && key(*prev)==key(t) && prev->lowerJ+2==t.lowerJ)
            l.transferFromPrevious=t.phase*prev->phase*average([&](const auto& r) {
                return r.coupling(prev->lowerJ,prev->upperJ,t.lowerL,t.upperL);
            });
        out.push_back(l);
        prev=line;
    }
}
}
