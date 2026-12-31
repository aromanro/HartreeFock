#include "MolecularCollisions.h"
#include "LinearRovibrational.h"
#include "CollisionImpact.h"
#include "CollisionChains.h"
#include <unsupported/Eigen/FFT>
#include <algorithm>
#include <map>
#include <numeric>
#include <tuple>

namespace HartreeFock {
namespace {
    using Stop=const std::atomic_bool*;
    using Ladder=std::vector<MultipoleLevel>;
    using Pair=std::array<double,2>;
    void check(Stop stop) {
        if(stop && *stop) throw std::runtime_error("Molecular collision calculation cancelled.");
    }

    struct Species {
        const CollisionSpecies& input;
        double mass;
        Eigen::Vector3d mu;
        Eigen::Matrix3d q;
        Pair strength; // squared spherical-tensor norms by rank

        explicit Species(const CollisionSpecies& s) : input(s),mass(s.rotor.massesU.sum()),
            mu(s.rotor.axes.transpose()*s.response.dipoleAu),
            q(s.rotor.axes.transpose()*s.response.quadrupoleAu*s.rotor.axes) {
            if(!(mass>0. && std::isfinite(mass) && s.response.alphaAu>0. &&
                 std::isfinite(s.response.alphaAu) && s.evenSpinWeight>=0. && s.oddSpinWeight>=0. &&
                 std::isfinite(s.evenSpinWeight) && std::isfinite(s.oddSpinWeight) &&
                 (s.evenSpinWeight>0. || s.oddSpinWeight>0.)) ||
               !mu.allFinite() || !q.allFinite())
                throw std::invalid_argument("Check molecular mass, moments, response and spin weights.");
            // A closed-shell atom has no permanent moments. Remove only
            // numerical noise for molecular ranks absent by symmetry.
            strength={mu.squaredNorm(),(2./3.)*q.squaredNorm()};
            if(s.rotor.rotor==Rotor::Linear) strength={mu[0]*mu[0],q(0,0)*q(0,0)};
            for(auto& x:strength) if(x<1.e-20 || s.rotor.rotor==Rotor::Atom) x=0.;
        }
        Ladder ladder(int rank,int last,Stop stop,int l=0) const {
            return MultipoleLadder(input.rotor,mu,q,rank,last,stop,l);
        }
        bool active() const { return strength[0] || strength[1]; }
    };

    impact::ThermalGas capture(const Species& a,const Species& b,double T,PairCapture& out) {
        const auto& x=a.input.response;
        const auto& y=b.input.response;
        // Mean dipole-induced dipole energy -alpha_B <E_A^2>/2,
        // and the second cumulant of the orientational free energy.
        out.dispersion=DispersionC6(x,y);
        out.induction=a.strength[0]*y.alphaAu+b.strength[0]*x.alphaAu;
        out.orientation=a.strength[0]*b.strength[0]/(3.*BoltzmannHartreePerK*T);
        impact::ThermalGas gas(T,ElectronMassesPerU/(1./a.mass+1./b.mass),
                               out.dispersion+out.induction+out.orientation);
        out.width=gas.capture();
        return gas;
    }

    // Fourier power of C_Lm(Rhat)/R^(L+1), summed over m for a straight
    // path R=(b,0,vt). Divide out 1/(v b^L)^2. The orientation averages
    // for DD, DQ/QD and QQ multiply the corresponding L=2,3,4 powers.
    double power(int L,double x) {
        constexpr int perUnit=512,end=24*perUnit;
        if(x>=24.) return 0.;
        static const auto table=[] {
            std::vector<std::array<double,3>> values(end+1);
            values[0]={8./9.,32./45.,(14./5.)*(16./35.)};
            constexpr double factorial[]={1.,1.,2.,6.,24.,120.,720.,5040.,40320.};
            constexpr double average[]={2./3.,1.,14./5.};
            for(int i=1;i<=end;++i) {
                const double z=double(i)/perUnit;
                double k[5]={std::cyl_bessel_k(0.,z),std::cyl_bessel_k(1.,z)};
                for(int m=2;m<=4;++m) k[m]=k[m-2]+2.*(m-1)*k[m-1]/z;
                double factor=2*z;
                for(int rank=2;rank<=4;++rank) {
                    factor*=z;
                    double sum=0.;
                    for(int m=0;m<=rank;++m)
                        sum+=(m ? 2. : 1.)*k[m]*k[m]/(factorial[rank-m]*factorial[rank+m]);
                    values[i][rank-2]=average[rank-2]*factor*factor*sum;
                }
            }
            return values;
        }();
        const double t=perUnit*x;
        const int i=int(t);
        return std::lerp(table[i][L-2],table[i+1][L-2],t-i);
    }

    struct Term { double gap,weight; };
    using Bath=std::vector<Term>;
    Bath thermal(const Species& b,const Ladder& levels,double kT,int last,Stop stop) {
        Bath terms;
        double partition=0.;
        const double scale=(std::max)(b.input.evenSpinWeight,b.input.oddSpinWeight);
        for(const auto& l:levels) {
            if(l.J>last) break;
            check(stop);
            const double spin=l.exchangeParity<0 ? b.input.oddSpinWeight/scale :
                l.exchangeParity>0 ? b.input.evenSpinWeight/scale : 1.;
            const double p=spin*(2*l.J+1)*std::exp(-l.energyCm/kT);
            partition+=p;
            for(const auto& t:l.jumps)
                if(p*t.probability>1.e-14) terms.push_back({t.gapCm,p*t.probability});
        }
        if(!(partition>0.) || terms.empty()) throw std::runtime_error("Empty thermal collision partner spectrum.");
        for(auto& t:terms) t.weight/=partition;
        std::sort(terms.begin(),terms.end(),[](auto a,auto b){return a.gap<b.gap;});
        return terms;
    }

    // At short encounter times a large number of partner transitions can
    // fall within a single kernel. Conserve area and first moment in narrow
    // bins of scaled frequency. Sparse spectra are summed directly.
    struct Overlap {
        const Bath* raw=nullptr;
        Bath compact;
        static constexpr int ticks=64,half=16384,margin=24*ticks;
        int firstRank=0;
        std::array<std::vector<double>,2> convolution;

        // Dense tops repeatedly sample nearly the same overlap. On the
        // central interval, preconvolve both powers on a uniform grid in
        // x=gap*t. The discarded margin is the entire kernel support:
        // no circular wrap or missing outside stick can affect a query.
        void tabulate(const Bath& bath,double scale,int rank) {
            std::vector<double> sticks(2*half),kernel(2*half);
            int count=0;
            for(const auto& term:bath) {
                const double position=half-term.gap*scale*ticks;
                if(position<=0. || position>=2*half-1) continue;
                const int i=int(position);
                sticks[i]+=term.weight*(i+1.-position);
                sticks[i+1]+=term.weight*(position-i);
                ++count;
            }
            if(count<1024) return;
            firstRank=rank;
            Eigen::FFT<double> fft;
            std::vector<std::complex<double>> spectrum,filter;
            fft.fwd(spectrum,sticks);
            for(int k=0;k<2;++k) {
                kernel[0]=power(rank+k,0.);
                for(int i=1;i<margin;++i)
                    kernel[i]=kernel[2*half-i]=power(rank+k,double(i)/ticks);
                fft.fwd(filter,kernel);
                for(size_t i=0;i<filter.size();++i) filter[i]*=spectrum[i];
                fft.inv(convolution[k],filter);
            }
        }
        void prepare(const Bath& bath,double scale,int rank,bool dense) {
            raw=&bath;
            if(bath.size()<256) return;
            if(dense && bath.size()>=1024) tabulate(bath,scale,rank);
            for(size_t i=0;i<bath.size();) {
                const double start=bath[i].gap,limit=start+1./(64*scale);
                double first=0.,weight=0.;
                do {
                    first+=(bath[i].gap-start)*bath[i].weight;
                    weight+=bath[i++].weight;
                } while(i<bath.size() && bath[i].gap<limit);
                compact.push_back({start+first/weight,weight});
                if(compact.size()>=(std::min)(bath.size()/2,size_t(16384))) {
                    Bath().swap(compact);
                    return;
                }
            }
        }
        double sum(int rank,double gap,double scale) const {
            const double x=gap*scale*ticks;
            if(firstRank && std::abs(x)<half-margin-1) {
                const auto& f=convolution[rank-firstRank];
                const int i=int(x+half);
                const double y=std::lerp(f[i],f[i+1],x+half-i);
                // In the tails direct summation avoids FFT roundoff.
                if(y>1.e-12) return y;
            }
            const auto& terms=compact.empty() ? *raw : compact;
            const double radius=24./scale;
            auto i=std::lower_bound(terms.begin(),terms.end(),-gap-radius,
                [](const auto& t,double x){return t.gap<x;});
            double s=0.;
            for(;i!=terms.end() && i->gap<radius-gap;++i)
                s+=i->weight*power(rank,scale*std::abs(i->gap+gap));
            return s;
        }
    };

    struct Transfer {
        double gap,weight; // strength includes the absorber multipole norm
        Pair born{};
    };
    struct Path {
        impact::Encounter grid;
        std::array<Overlap,2> bath;
    };

    void integrate(MolecularLevel& level,std::vector<Transfer>& terms,const std::vector<Path>& paths,
                   const Pair& strength,int offset,double fraction,Stop stop) {
        for(const auto& e:paths) {
            check(stop);
            std::array<double,3> sum{};
            for(size_t i=0;i<terms.size();++i) {
                auto& t=terms[i];
                for(int b=0;b<2;++b) if(strength[b]) {
                    const int L=level.jumps[i].rank+1+b;
                    t.born[b]=t.weight*strength[b]*e.bath[b].sum(L,t.gap,e.grid.scale);
                    sum[L-2]+=t.born[b];
                } else t.born[b]=0.; // a different perturber may lack this rank
            }
            if(!(sum[0]+sum[1]+sum[2])) continue;
            // All simultaneous channels share a single probability budget.
            // Saturate their sum, then distribute it in Born proportions.
            std::array<double,3> flux{};
            for(const auto& v:e.grid.speeds) {
                const double r=v.inverseArea;
                const double p=v.prefactor*(sum[0]+r*(sum[1]+r*sum[2]));
                const double f=v.flux*v.prefactor*(p>0. ? -std::expm1(-p)/p : 1.);
                flux[0]+=f;
                flux[1]+=f*r;
                flux[2]+=f*r*r;
            }
            for(size_t i=0;i<terms.size();++i) {
                auto& j=level.jumps[i];
                for(int b=0;b<2;++b)
                    j.rates[offset+b]+=fraction*terms[i].born[b]*flux[j.rank-1+b];
            }
        }
    }

    // The straight path neglects translation-rotation energy exchange.
    // Thin the excess direction of each jump, channel by channel, so the
    // two Boltzmann fluxes agree, including at the upper J boundary.
    void balance(std::vector<MolecularLevel>& levels,int count,double kT,Stop stop) {
        for(int i=0;i<count;++i) {
            check(stop);
            auto& a=levels[i];
            for(auto& t:a.jumps) {
                auto& b=levels.at(t.target);
                auto it=std::find_if(b.jumps.begin(),b.jumps.end(),[&](const auto& u){
                    return u.target==i && u.rank==t.rank;
                });
                if(it==b.jumps.end()) t.rates={};
                else if(t.target>i) {
                    const double ratio=(2.*b.J+1)/(2.*a.J+1)*std::exp((a.energyCm-b.energyCm)/kT);
                    for(size_t n=0;n<t.rates.size();++n) {
                        auto& f=t.rates[n];
                        auto& r=it->rates[n];
                        if(!r || !ratio) f=0.;
                        else if(f>ratio*r) f=ratio*r;
                        else r=f/ratio;
                    }
                }
                a.loss+=std::accumulate(t.rates.begin(),t.rates.end(),0.);
            }
        }
    }

    int bathCutoff(const Species& s,double kT) {
        const double c=s.input.rotor.rotationalCm[2];
        if(!(c>0. && std::isfinite(c))) throw std::invalid_argument("Invalid partner rotational constant.");
        const double limit=std::ceil(std::sqrt(32.*kT/c));
        if(!(limit<=(s.input.rotor.rotor==Rotor::Linear ? 2048 : 99)))
            throw std::length_error("Partner rotor exceeds the thermal J limit. Use common molecular widths or lower T.");
        return int(limit);
    }

    struct PartnerBath {
        std::array<Bath,2> spectrum;
        std::vector<Path> paths;
        void prepare(const Species& s,const impact::ThermalGas& gas,int order,double kT,
                     const std::array<Ladder,2>* source,Stop stop,bool dense,int jobs,const PropertyProgress& progress) {
            if(!s.active()) return;
            const int last=bathCutoff(s,kT);
            for(int b=0;b<2;++b) if(s.strength[b]) {
                if(source) spectrum[b]=thermal(s,(*source)[b],kT,last,stop);
                else spectrum[b]=thermal(s,s.ladder(1+b,last,stop),kT,last,stop);
            }
            auto grid=impact::encounters(gas,1.,order,32);
            paths.resize(grid.size());
            RunSurfaceJobs(dense ? jobs : 1,grid.size(),8.*1024*1024,"Thermal collision spectrum",progress,stop,
                [&](size_t i,Stop cancel) {
                    auto& e=paths[i];
                    e.grid=std::move(grid[i]);
                    for(int b=0;b<2;++b) if(s.strength[b]) {
                        check(cancel);
                        e.bath[b].prepare(spectrum[b],e.grid.scale,2+b,dense);
                    }
                });
        }
    };
}

const MolecularJump* MolecularLevel::jump(int target,int rank) const {
    // The rank blocks and their targets are sorted.
    const auto it=std::lower_bound(jumps.begin(),jumps.end(),std::pair(rank,target),
        [](const auto& t,const auto& key){return std::pair(t.rank,t.target)<key;});
    return it!=jumps.end() && it->target==target && it->rank==rank ? &*it : nullptr;
}

int MolecularCollisionRates::index(int j,int sub) const {
    if(j<0 || j>=stride || sub<0 || sub>(linear ? j : 2*j))
        throw std::invalid_argument("Invalid molecular rotor index.");
    const int i=linear ? sub*stride+j : j*j+sub;
    if(i>=int(levels.size())) throw std::invalid_argument("Missing molecular collision ladder.");
    return i;
}

double MolecularCollisionRates::width(int lower,int upper) const {
    return capture+.5*(levels.at(lower).loss+levels.at(upper).loss);
}

MolecularCollisionRates MolecularCollisions(const CollisionSpecies& absorber,const CollisionSpecies* partner,
        double fraction,double T,int maxJ,int maxLinearL,Stop cancel,int jobs,
        const PropertyProgress& progress,int order) {
    check(cancel);
    const bool linear=absorber.rotor.rotor==Rotor::Linear;
    if(!(fraction>0. && fraction<=1.) || (fraction<1. && !partner) ||
       !(T>0. && std::isfinite(T)) || (maxJ>=0 && !(T>=100. && T<=1000.)) ||
       maxJ < -1 || maxJ>(linear ? 2048 : 97) || maxLinearL<0 ||
       maxLinearL>(linear && maxJ>=0 ? (std::min)(maxJ,32) : 0) ||
       order<4 || order>20 || jobs<0 || absorber.rotor.rotor==Rotor::Atom)
        throw std::invalid_argument("Check molecular fraction, partner, temperature, rotor and quadrature.");
    const Species a(absorber);
    MolecularCollisionRates result;
    result.linear=linear;
    result.stride=maxJ+1;
    const auto selfGas=capture(a,a,T,result.self);
    std::optional<Species> b;
    std::optional<impact::ThermalGas> foreignGas;
    if(partner) {
        b.emplace(*partner);
        foreignGas=capture(a,*b,T,result.foreign);
    }
    result.capture=fraction*result.self.width+(1.-fraction)*result.foreign.width;
    if(!(result.capture>0. && std::isfinite(result.capture)))
        throw std::runtime_error("Molecular capture width out of range.");
    if(maxJ<0) return result;
    const auto count=[&](int j){return linear ? j+1 : (j+1)*(j+1);};
    const int n=count(maxJ),guard=count(maxJ+2);
    if(!a.active()) {
        result.levels.resize((maxLinearL+1)*n);
        return result;
    }
    const double kT=BoltzmannHartreePerK*T*impact::cm;
    if(progress) progress("Building molecular collision ladders",0,0);
    const int last=(std::max)(maxJ+2,bathCutoff(a,kT));
    std::array<Ladder,2> source;
    PartnerBath self,foreign;
    for(int l=0;l<=maxLinearL;++l) {
        for(int r=0;r<2;++r) if(a.strength[r])
            source[r]=a.ladder(r+1,l ? maxJ+2 : last,cancel,l);
        if(!l) {
            const bool dense=!linear && maxJ>=18;
            self.prepare(a,selfGas,order,kT,&source,cancel,dense,jobs,progress);
            if(b && fraction<1.) foreign.prepare(*b,*foreignGas,order,kT,nullptr,cancel,dense,jobs,progress);
        }
        // Keep reverse jumps even when their source is above the last
        // optical shell. Remove the two guard shells only after balancing.
        std::vector<MolecularLevel> levels(guard);
        RunSurfaceJobs(jobs,guard,131072.,"Molecular multipole transfer",progress,cancel,
            [&](size_t i,Stop stop) {
                if(i<size_t(l)) return;
                auto& level=levels[i];
                std::vector<Transfer> terms;
                for(int r=0;r<2;++r) if(a.strength[r]) {
                    const auto& from=source[r][i];
                    level.J=from.J;
                    level.energyCm=from.energyCm;
                    for(const auto& t:from.jumps) {
                        const int target=linear ? t.J : t.J*t.J+t.sublevel;
                        if(target==int(i) || t.probability<1.e-14) continue;
                        level.jumps.push_back({target,r+1,t.amplitude/std::abs(t.amplitude)});
                        terms.push_back({t.gapCm,t.probability*a.strength[r]});
                    }
                }
                integrate(level,terms,self.paths,a.strength,0,fraction,stop);
                if(!foreign.paths.empty()) integrate(level,terms,foreign.paths,b->strength,2,1.-fraction,stop);
                std::sort(level.jumps.begin(),level.jumps.end(),[](const auto& x,const auto& y) {
                    return std::tie(x.rank,x.target)<std::tie(y.rank,y.target);
                });
            });
        balance(levels,n,kT,cancel);
        for(int i=0;i<n;++i) {
            auto& jumps=levels[i].jumps;
            // Out-of-window losses are in the width but cannot mix lines.
            std::erase_if(jumps,[n](const auto& t){return t.target>=n;});
            if(l) for(auto& t:jumps) t.target+=l*n;
            result.levels.push_back(std::move(levels[i]));
        }
    }
    return result;
}

std::vector<InfraredLine> MolecularGasLines(const std::vector<RotationalLine>& lines,
        double mass,const MolecularCollisionRates& rates,bool mix,Stop cancel) {
    check(cancel);
    if(!(mass>0. && std::isfinite(mass)))
        throw std::invalid_argument("Provide a positive absorber mass.");
    std::vector<InfraredLine> output;
    std::vector<impact::Component> states;
    // Taking the phase alone promotes a roundoff-sized satellite to a
    // full-strength mixing candidate. It can displace an allowed link
    // in the sparse chain. Keep its absorption and width, and scale the
    // phase threshold separately for each band, including weak bands.
    std::map<int,double> bandArea;
    if(mix && !rates.linear) for(const auto& l:lines) {
        check(cancel);
        bandArea[l.mode]+=l.weight;
    }
    if(mix) states.reserve(lines.size());
    else output.reserve(lines.size());
    for(const auto& l:lines) {
        check(cancel);
        const int a=rates.index(l.lowerJ,l.lowerSublevel),b=rates.index(l.upperJ,l.upperSublevel);
        if(l.mode<0 || std::abs(l.upperJ-l.lowerJ)>1 || !(l.wavenumberCm>0. && l.weight>=0.) ||
           !std::isfinite(l.wavenumberCm) || !std::isfinite(l.weight) || !std::isfinite(std::abs(l.opticalAmplitude)))
            throw std::invalid_argument("Invalid molecular rotational line.");
        if(!mix) output.push_back({l.wavenumberCm,l.weight,mass,rates.width(a,b)});
        else {
            impact::Component c{a,b};
            if((rates.linear || l.weight>1.e-14*bandArea.at(l.mode)) && std::abs(l.opticalAmplitude)>0.)
                c.phase=l.opticalAmplitude/std::abs(l.opticalAmplitude);
            states.push_back(c);
        }
    }
    if(!mix) return output;
    auto key=[&](int i) {
        const auto& l=lines[i];
        // Odd and even J can be connected for a heteronuclear dipole.
        // Preserve the e/f ladder when both members of a bending
        // doublet occur at the same J in the same vibrational band.
        return std::tuple(l.mode,l.upperJ-l.lowerJ,rates.linear ? l.upperSublevel : l.exchangeParity,
                          rates.linear ? l.upperParity : 0);
    };
    auto coupling=[&](const RotationalLine& line,const auto& a,const auto& b,const MolecularJump& first) {
        const int step=rates.levels[b.lower].J-line.lowerJ;
        double total=0.;
        for(int rank=1;rank<=2;++rank) {
            const auto* lower=rates.levels[a.lower].jump(b.lower,rank);
            if(!lower) continue;
            // Visit each pair once, even if both ranks have a path.
            if(rank<first.rank) return 0.;
            const auto* back=rates.levels[b.lower].jump(a.lower,rank);
            const auto* upper=rates.levels[a.upper].jump(b.upper,rank);
            const auto* reverse=rates.levels[b.upper].jump(a.upper,rank);
            if(!back || !upper || !reverse) continue;
            double magnitude=0.;
            for(size_t k=0;k<lower->rates.size();++k)
                magnitude+=std::sqrt(std::sqrt(lower->rates[k]*back->rates[k]*upper->rates[k]*reverse->rates[k]));
            // Close the four matrix elements around the rectangle. All
            // arbitrary rotor eigenvector phases cancel in this product.
            const double phase=std::real(a.phase*upper->phase*std::conj(b.phase*lower->phase));
            total+=magnitude*phase*MultipoleRecoupling(line.lowerJ,line.upperJ,step,rank);
        }
        return total;
    };
    return impact::chains(lines,mass,rates,states,cancel,key,coupling);
}

void AppendLinearMolecularGasLines(std::vector<InfraredLine>& output,
        const std::vector<LinearRovibrationalLine>& lines,double mass,double fraction,double cutoff,
        const MolecularCollisionRates& rates,bool mixing,Stop cancel) {
    std::map<std::tuple<int,int,int,int,int,int,int>,int> bands;
    std::vector<RotationalLine> selected;
    for(const auto& t:lines) {
        check(cancel);
        const double area=t.weight*IRKmPerMolFactor;
        if(area<cutoff || !(area>0.)) continue;
        if(rates.levels.empty()) {
            output.push_back({t.wavenumberCm,area*fraction,mass,rates.capture});
            continue;
        }
        // The quadrupole preserves total parity. At fixed e/f, even
        // and odd J stay separate, also for unequal oxygen ends.
        const auto key=std::tuple(t.lower,t.upper,t.lowerL,t.upperL,t.lowerParity,t.upperParity,t.lowerJ%2);
        const int band=bands.try_emplace(key,int(bands.size())).first->second;
        auto& line=selected.emplace_back(RotationalLine{band,t.lowerJ,t.upperJ,t.lowerL,t.upperL,
                                                      t.wavenumberCm,area*fraction});
        // The bare angular phase cancels along one branch. A coupled
        // transition can change sign with J through intensity borrowing.
        line.opticalAmplitude=double(t.phase);
    }
    if(!selected.empty()) {
        const auto gas=MolecularGasLines(selected,mass,rates,mixing,cancel);
        output.insert(output.end(),gas.begin(),gas.end());
    }
}

void WaterMolecularPhases(std::vector<RotationalLine>& lines,const NormalModes& m,int last,Stop cancel) {
    if(m.exchangeAxis!=1) throw std::invalid_argument("Expected the water bisector on the b axis.");
    const auto b=MultipoleLadder(m,Eigen::Vector3d::UnitY(),Eigen::Matrix3d::Zero(),1,last,cancel);
    const auto a=MultipoleLadder(m,Eigen::Vector3d::UnitX(),Eigen::Matrix3d::Zero(),1,last,cancel);
    for(auto& line:lines) {
        check(cancel);
        const int lo=line.lowerJ*line.lowerJ+line.lowerSublevel;
        const int hi=line.upperJ*line.upperJ+line.upperSublevel;
        const int parity=b.at(lo).exchangeParity*b.at(hi).exchangeParity;
        const auto old=line.opticalAmplitude;
        line.opticalAmplitude={}; // widths only for a satellite without a rigid counterpart
        // Use the phases of the same eigenvectors as the collision
        // matrix. In the b,c,a quantization frame a-type lines are imaginary.
        const bool flip=parity<0;
        const double allowed=flip ? old.imag() : old.real(),other=flip ? old.real() : old.imag();
        if(parity && std::abs(allowed)>1.e-12 && std::abs(other)<1.e-8*std::abs(allowed)) {
            for(const auto& jump:(flip ? a : b).at(lo).jumps)
                if(jump.J==line.upperJ && jump.sublevel==line.upperSublevel) {
                    line.opticalAmplitude=double(line.parentPhase)*jump.amplitude;
                    break;
                }
        }
    }
}
}
