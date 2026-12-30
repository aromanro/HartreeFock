#pragma once
#include "Constants.h"
#include "ElectronicSpectrum.h"
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace HartreeFock::impact {
    using std::numbers::pi;
    inline constexpr double cm=Spectral::wavenumberPerHartree;

    struct ThermalGas {
        double speed,area,density;
        ThermalGas(double T,double reducedMass,double c6) {
            if(!(T>0. && std::isfinite(T) && c6>0. && std::isfinite(c6) &&
                 reducedMass>0. && std::isfinite(reducedMass)))
                throw std::invalid_argument("Check collision temperature, mass and C6.");
            const double kT=BoltzmannHartreePerK*T;
            speed=std::sqrt(2*kT/reducedMass);
            area=3*std::cbrt(c6/(4*kT)); // b_capture squared at v = speed
            density=101325.*std::pow(Bohr*1.e-10,3)/(1.380649e-23*T);
        }
        double capture() const {
            return density*cm*pi*area*speed*std::tgamma(5./3.)/std::tgamma(1.5);
        }
    };

    // Gauss-Legendre on [0,1].
    using Rule=std::vector<std::pair<double,double>>;
    inline Rule rule(int n) {
        Rule result;
        for(int i=1;i<=n;++i) {
            double x=std::cos(pi*(i-.25)/(n+.5)),d=0.;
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
            result.emplace_back(.5*(1+x),1./((1.-x*x)*d*d));
        }
        return result;
    }

    // Work in encounter time t=b/v so that the expensive sum over bath
    // frequencies is independent of speed. y=(v/v0)^2 and t0=bc(v0)/v0.
    // b>=bc(v) implies y>=(t0/t)^(3/2). The Maxwell flux times 2 pi b db
    // is 4 sqrt(pi) v0^3 t^2 y^3 exp(-y) dlog(y) dlog(t).
    struct Encounter {
        double scale;
        // Rank-2 power prefactor mu^4/(v^6 t^4), flux in cm^-1/atm.
        // Each additional multipole rank contributes a factor 1/b^2.
        struct Sample { double prefactor, flux, inverseArea; };
        std::vector<Sample> speeds;
    };
    inline std::vector<Encounter> encounters(const ThermalGas& gas,double mu,int order,int panels=16) {
        std::vector<Encounter> result;
        const auto nodes=rule(order);
        const double t0=std::sqrt(gas.area)/gas.speed;
        const double norm=gas.density*cm*4*std::sqrt(pi)*std::pow(gas.speed,3);
        // Truncate the Maxwell tail at y=48 and the resonant t^-2 tail
        // at t/t0=exp(13). Split both smooth log integrals into panels.
        const double start=-std::log(48.)*2./3.,step=(13.-start)/panels;
        for(int i=0;i<panels;++i) for(auto [x,wx]:nodes) {
            const double logt=start+step*(i+x),t=t0*std::exp(logt);
            const double flux=norm*t*t*step*wx;
            const double amplitude=std::pow(mu/t,4)/std::pow(gas.speed,6);
            const double low=-1.5*logt,length=std::log(48.)-low;
            const int count=int(std::ceil(length/1.5));
            Encounter e{t/cm,{}};
            for(int p=0;p<count;++p) for(auto [z,w]:nodes) {
                const double y=std::exp(low+(p+z)*length/count),y3=y*y*y;
                e.speeds.push_back({amplitude/y3,flux*w*length/count*y3*std::exp(-y),
                                    1./(gas.speed*gas.speed*y*t*t)});
            }
            result.push_back(std::move(e));
        }
        return result;
    }

}
