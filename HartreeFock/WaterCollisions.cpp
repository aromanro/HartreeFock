#include "WaterCollisions.h"
#include "CollisionImpact.h"
#include "CollisionChains.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <tuple>

namespace HartreeFock {
namespace {
    using Stop=const std::atomic_bool*;
    constexpr double cm=Spectral::wavenumberPerHartree;
    constexpr double reducedMass=.5*(15.99491461957+2*1.00782503223)*ElectronMassesPerU;

    void check(Stop stop) {
        if(stop && *stop) throw std::runtime_error("Water collision calculation cancelled.");
    }

    using impact::Encounter;
    using impact::encounters;
    struct ThermalGas : impact::ThermalGas {
        ThermalGas(double T,double mu)
            : impact::ThermalGas(T,reducedMass,std::pow(mu,4)/(3*(BoltzmannHartreePerK*T))) {
            if(!(mu>0.)) throw std::invalid_argument("Provide a positive permanent dipole for water.");
        }
    };

    // Isotropically averaged Fourier power of the dipole-dipole tensor.
    // R=(b,0,vt). Differentiate the transform 2 K0(x)/v of 1/R twice.
    // In units 2/(v b^2) the independent components xx,yy,zz,xz are
    // x^2 K0 + x K1, -x K1, -x^2 K0 and +/- i x^2 K1.
    double power(double x) {
        constexpr int perUnit=512,end=24*perUnit;
        if(x>=24.) return 0.;
        static const auto table=[] {
            std::vector<double> data(end+1);
            data[0]=8./9.;
            for(int i=1;i<=end;++i) {
                const double z=double(i)/perUnit;
                const double a=z*z*std::cyl_bessel_k(0.,z),b=z*std::cyl_bessel_k(1.,z);
                data[i]=(4./9.)*((a+b)*(a+b)+b*b+a*a+2*z*z*b*b);
            }
            return data;
        }();
        const double t=x*perUnit;
        const int i=int(t);
        return std::lerp(table[i],table[i+1],t-i);
    }

    int index(const RotorJump& t) { return t.J*t.J+t.J+t.Ka-t.Kc; }
    int index(int j,int sub) {
        if(j<0 || j>96 || sub<0 || sub>2*j) throw std::invalid_argument("Invalid water rotor sublevel.");
        return j*j+sub;
    }

    // Thermal spectrum of the ground vibrational state of the collision
    // partner. Opposite signed jumps can exchange energy resonantly.
    struct Bath {
        struct Term { double gap,weight; };
        std::vector<Term> transitions;
        Bath(const std::vector<RotorLevel>& levels,int last,double kT) {
            double partition=0.;
            for(const auto& l:levels) {
                if(l.J>last) break;
                const double p=(l.exchangeParity<0 ? 3. : 1.)*(2*l.J+1)*std::exp(-l.energyCm/kT);
                partition+=p;
                for(const auto& t:l.jumps)
                    if(p*t.probability>1.e-14) transitions.push_back({t.gapCm,p*t.probability});
            }
            for(auto& t:transitions) t.weight/=partition;
            std::sort(transitions.begin(),transitions.end(),[](auto a,auto b){return a.gap<b.gap;});
        }
        double overlap(double gap,double scale) const {
            const double radius=24./scale;
            auto i=std::lower_bound(transitions.begin(),transitions.end(),-gap-radius,
                [](const auto& a,double x){return a.gap<x;});
            double sum=0.;
            for(;i!=transitions.end() && i->gap<radius-gap;++i)
                sum+=i->weight*power(scale*std::abs(i->gap+gap));
            return sum;
        }
    };

    WaterLevel ratesFor(const RotorLevel& l,const Bath& bath,const std::vector<Encounter>& grid,Stop stop) {
        WaterLevel result{l.J,l.exchangeParity,l.energyCm,0.,{}};
        std::vector<double> gaps,weights;
        for(const auto& t:l.jumps) if(t.probability>1.e-14) {
            result.jumps.push_back({index(t),0.,t.amplitude});
            gaps.push_back(t.gapCm);
        }
        weights.resize(gaps.size());
        for(const auto& e:grid) {
            check(stop);
            double sum=0.;
            for(size_t i=0;i<gaps.size();++i) {
                const double a=result.jumps[i].amplitude;
                weights[i]=a*a*bath.overlap(gaps[i],e.scale);
                sum+=weights[i];
            }
            if(!sum) continue;
            // Independent-event approximation for the thermally averaged
            // bath. At most one transfer is counted per glancing collision.
            double flux=0.;
            for(const auto& v:e.speeds) flux+=v.flux*(-std::expm1(-v.prefactor*sum));
            for(size_t i=0;i<gaps.size();++i)
                result.jumps[i].rate+=flux*(weights[i]/sum);
        }
        std::sort(result.jumps.begin(),result.jumps.end(),[](auto a,auto b){return a.target<b.target;});
        return result;
    }
}

void ValidateWaterCollisionTemperature(double T) {
    if(!(T>=100. && T<=1000.))
        throw std::invalid_argument("Use 100 to 1000 K for state-dependent water widths.");
}

double WaterCaptureWidth(double T,double mu) { return ThermalGas(T,mu).capture(); }

const WaterJump* WaterCollisionRates::jump(int from,int to) const {
    const auto& row=levels.at(from).jumps;
    const auto i=std::lower_bound(row.begin(),row.end(),to,[](const auto& a,int b){return a.target<b;});
    return i!=row.end() && i->target==to ? &*i : nullptr;
}

double WaterCollisionRates::width(int lower,int upper) const {
    return capture+.5*(levels.at(lower).loss+levels.at(upper).loss);
}

WaterCollisionRates WaterSelfCollisions(double T,double mu,const Eigen::Vector3d& abc,int axis,int maxJ,
                                      Stop cancel,int order,int jobs,const PropertyProgress& progress) {
    check(cancel);
    ValidateWaterCollisionTemperature(T);
    if(!(mu>0. && mu<=10.) || !abc.allFinite() || abc[2]<=0. || abc[0]<abc[1] || abc[1]<abc[2] ||
       axis<0 || axis>1 || maxJ<0 || maxJ>95 || order<4 || order>20 || jobs<0)
        throw std::invalid_argument("Check water permanent dipole, rotational constants, J and quadrature.");
    const double kT=BoltzmannHartreePerK*cm*T;
    const double limit=std::ceil(std::sqrt(36*kT/abc[2]));
    if(limit>96.) throw std::length_error("Water bath needs more than 96 rotational shells.");
    const int bathJ=int(limit);
    const ThermalGas gas(T,mu);
    const auto grid=encounters(gas,mu,order);
    const auto ladder=WaterDipoleLadder(abc,axis,(std::max)(maxJ+1,bathJ),cancel);
    const Bath bath(ladder,bathJ,kT);
    WaterCollisionRates result;
    result.capture=gas.capture();
    // A guard shell supplies the reverse of every thermally retained jump.
    result.levels.resize((maxJ+2)*(maxJ+2));
    RunSurfaceJobs(jobs,result.levels.size(),65536.,"Water dipole transfer rates",progress,cancel,
        [&](size_t i,Stop stop){result.levels[i]=ratesFor(ladder[i],bath,grid,stop);});
    for(int i=0;i<(maxJ+1)*(maxJ+1);++i) {
        check(cancel);
        auto& l=result.levels[i];
        for(auto& t:l.jumps) {
            if(t.target>i) {
                auto& r=result.levels.at(t.target);
                auto reverse=std::find_if(r.jumps.begin(),r.jumps.end(),[&](auto& b){return b.target==i;});
                // Thin only the excess direction so the population flux
                // balances exactly. A missing reverse is a roundoff tail.
                if(reverse==r.jumps.end()) t.rate=0.;
                else {
                    const double ratio=(2.*r.J+1)/(2.*l.J+1)*std::exp((l.energyCm-r.energyCm)/kT);
                    if(t.rate>ratio*reverse->rate) t.rate=ratio*reverse->rate;
                    else if(ratio>0.) reverse->rate=t.rate/ratio;
                }
            } else if(!result.jump(t.target,i)) t.rate=0.;
            l.loss+=t.rate;
        }
    }
    result.levels.resize((maxJ+1)*(maxJ+1));
    result.transverse=WaterDipoleLadder(abc,1-axis,maxJ,cancel);
    return result;
}

namespace {
    // Use the same rigid-rotor phases on all four sides of a transfer
    // rectangle. Eigenvector signs cancel in their product. The common i
    // on transverse optical matrix elements cancels against its conjugate.
    double opticalAmplitude(const WaterCollisionRates& r,int a,int b) {
        if(const auto* t=r.jump(a,b)) return t->amplitude;
        for(const auto& t:r.transverse.at(a).jumps)
            if(index(t)==b) return t.amplitude;
        return 0.; // a vibration-induced satellite with no rigid counterpart
    }

}

std::vector<InfraredLine> WaterGasLines(const std::vector<RotationalLine>& lines,
        double mass,const WaterCollisionRates& rates,bool mix,Stop cancel) {
    check(cancel);
    if(!(mass>0. && std::isfinite(mass)))
        throw std::invalid_argument("Provide a positive water mass.");
    std::vector<InfraredLine> output;
    if(!mix) output.reserve(lines.size());
    std::vector<impact::Component> states;
    if(mix) states.reserve(lines.size());
    for(const auto& l:lines) {
        check(cancel);
        const int a=index(l.lowerJ,l.lowerSublevel),b=index(l.upperJ,l.upperSublevel);
        if(l.mode<0 || std::abs(l.upperJ-l.lowerJ)>1 || !(l.wavenumberCm>0. && l.weight>=0.) ||
           !std::isfinite(l.wavenumberCm) || !std::isfinite(l.weight))
            throw std::invalid_argument("Invalid water rotational line.");
        if(!mix) output.push_back({l.wavenumberCm,l.weight,mass,rates.width(a,b)});
        else {
            impact::Component c{a,b};
            c.phase=l.parentPhase*opticalAmplitude(rates,a,b);
            states.push_back(c);
        }
    }
    if(!mix) return output;
    auto key=[&](int i) {
        const auto& l=lines[i];
        return std::tuple(l.mode,l.upperJ-l.lowerJ,l.exchangeParity);
    };
    std::array<double,97*3*2> recoupling{};
    auto coupling=[&](const RotationalLine& line,const auto& a,const auto& b,const WaterJump& lower) {
        const auto* back=rates.jump(lower.target,a.lower);
        const auto* upper=rates.jump(a.upper,b.upper);
        const auto* reverse=rates.jump(b.upper,a.upper);
        if(!back || !upper || !reverse) return 0.;
        const int step=rates.levels[lower.target].J-line.lowerJ;
        const double magnitude=std::sqrt(std::sqrt(lower.rate*back->rate*upper->rate*reverse->rate));
        const double sign=lower.amplitude*upper->amplitude*a.phase.real()*b.phase.real();
        auto& angular=recoupling.at(6*line.lowerJ+2*(line.upperJ-line.lowerJ+1)+step);
        if(!angular) angular=DipoleRecoupling(line.lowerJ,line.upperJ,step);
        return angular*std::copysign(magnitude,sign);
    };
    return impact::chains(lines,mass,rates,states,cancel,key,coupling);
}
}
