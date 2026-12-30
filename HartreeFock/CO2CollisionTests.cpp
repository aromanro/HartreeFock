#include "CO2Collisions.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    constexpr double temperature=296.75,rotorB=.3902;
    using Line=LinearRovibrationalLine;

    void require(bool ok,const char* message) {
        if(!ok) throw std::runtime_error(message);
    }

    void near(double got,double expected,double relative,const char* message) {
        require(std::isfinite(got) && std::abs(got-expected)<=relative*std::abs(expected)+1.e-14,message);
    }

    template<class Exception,class Action> void rejects(Action action,const char* message) {
        try { action(); }
        catch(const Exception&) { return; }
        throw std::runtime_error(message);
    }

    void transfers(const CO2CollisionRates& model) {
        // Independent SI capture calculation in examples/co2/cell.py. The
        // small tolerance includes rounding of mass and atomic time units.
        near(model.capture,.056154633623578414,2.e-8,"CO2 capture HWHM per atmosphere");
        const double kT=1.380649e-23*temperature/(6.62607015e-34*29979245800.);
        for(int l=0;l<=2;++l) {
            const auto& ladder=model.rates.at(l);
            require(!ladder.at(l).down && !ladder.at(l+1).down,"Transfer below the lowest J on a ladder");
            for(int j=l;j<=18;++j) {
                const double up=ladder.at(j).up,down=ladder.at(j+2).down;
                require(up>0. && down>0.,"Missing CO2 rotational transfer");
                const double ratio=(2.*j+5.)/(2.*j+1.)*std::exp(-rotorB*(4.*j+6.)/kT);
                near(up/down,ratio,2.e-10,"Quadrupole transfer violates detailed balance");
            }
        }
        // Test a perpendicular R ladder. The LDL pivots of its symmetric
        // tridiagonal relaxation matrix must remain strictly positive.
        double pivot=0.;
        for(int j=0;j<=16;j+=2) {
            const auto& a=model.rates.at(0).at(j);
            const auto& b=model.rates.at(1).at(j+1);
            const double width=model.width(j,j+1,0,1);
            near(width,model.capture+.5*(a.up+a.down+b.up+b.down),1.e-13,"Incorrect pressure width");
            double link=0.;
            if(j) {
                link=model.coupling(j-2,j-1,0,1);
                const double up=model.rates[0][j-2].up*model.rates[1][j-1].up;
                near(link,std::pow(up*a.down*b.down,.25),1.e-13,"Incorrect symmetrized transfer");
            }
            pivot=width-(j ? link*link/pivot : 0.);
            require(pivot>0.,"Nonpositive CO2 relaxation matrix");
        }
        const auto refined=CO2SelfCollisions(temperature,rotorB,18,2,nullptr,48);
        for(int j:{0,6,14}) {
            near(model.width(j,j+1,0,1),refined.width(j,j+1,0,1),.005,"Collision width quadrature");
            near(model.coupling(j,j+1,0,1),refined.coupling(j,j+1,0,1),.005,"Transfer quadrature");
        }
    }

    void nitrogenMixture(const CO2CollisionRates& self) {
        const NitrogenPartner partner{2.,1.,90.}; // synthetic rotor
        const auto n=CO2NitrogenCollisions(temperature,rotorB,18,2,partner);
        const auto uncoupled=CO2NitrogenCollisions(temperature,rotorB,18,2,{2.,0.,90.});
        near(n.capture,self.capture*std::cbrt(90./142.53282220188652)*
             std::sqrt(.5*(1.+44.0095/28.006148)),1.e-12,"Foreign mass or dispersion");
        near(uncoupled.width(4,4,0,1),n.capture,1.e-14,"Zero quadrupole must give capture alone");
        const double kT=1.380649e-23*temperature/(6.62607015e-34*29979245800.);
        near(n.rates[1][4].up/n.rates[1][6].down,13./9.*std::exp(-22.*rotorB/kT),
             2.e-10,"Foreign collision detailed balance uses the absorber spacing");
        const std::vector<Line> lines{{0,1,4,4,0,1,670.,1.,1,-1},{0,1,6,6,0,1,671.,1.,1,-1}};
        std::vector<InfraredLine> mixed;
        AppendCO2Lines(mixed,lines,44.,1.,0.,&self,true,nullptr,&n,.99);
        near(mixed[0].selfHwhmCmPerAtm,.01*self.width(4,4,0,1)+.99*n.width(4,4,0,1),
             1.e-13,"Partial pressure widths");
        near(mixed[1].transferFromPrevious,.01*self.coupling(4,4,0,1)+.99*n.coupling(4,4,0,1),
             1.e-13,"Partial pressure transfer");
        near(mixed[0].strengthKmPerMol,IRKmPerMolFactor,1.e-14,"Gas fraction entered line strength twice");
        rejects<std::invalid_argument>([&]{AppendCO2Lines(mixed,lines,44.,1.,0.,&self,true,nullptr,&n,1.1);},
                                       "Invalid nitrogen fraction");
        rejects<std::invalid_argument>([]{CO2NitrogenCollisions(temperature,rotorB,18,2,{2.,1.,-1.});},
                                       "Invalid cross dispersion");
    }

    void branchBlocks(const CO2CollisionRates& rates) {
        std::vector<Line> lines;
        // Interleave P, Q, R and both J parities in reverse order. Add a
        // second vibrational pair with an omitted intermediate line.
        for(int j=7;j>=2;--j) {
            for(int dj:{1,0,-1})
                lines.push_back({0,1,j,j+dj,0,1,669.+dj*.8*j+.01*j,(j+1.)/IRKmPerMolFactor,1,dj?1:-1});
            if(j%2==0) {
                lines.push_back({1,3,j,j+1,1,2,672.+j,j==4 ? 1.e-20 : 2./IRKmPerMolFactor,1,1});
                lines.push_back({1,3,j,j+1,1,2,672.1+j,3./IRKmPerMolFactor,-1,-1});
            }
        }
        constexpr double fraction=.37,cutoff=1.e-10;
        std::vector<InfraredLine> mixed,plain,common;
        AppendCO2Lines(mixed,lines,44.,fraction,cutoff,&rates,true,nullptr);
        AppendCO2Lines(plain,lines,44.,fraction,cutoff,&rates,false,nullptr);
        AppendCO2Lines(common,lines,44.,fraction,cutoff,nullptr,false,nullptr);
        require(mixed.size()+1==lines.size() && mixed.size()==plain.size() && mixed.size()==common.size(),
                "CO2 line cutoff or branch count");
        double expected=0.;
        for(const auto& l:lines) if(l.weight*IRKmPerMolFactor>=cutoff)
            expected+=fraction*l.weight*IRKmPerMolFactor;
        double retained=0.;
        int links=0;
        for(std::size_t i=0;i<mixed.size();++i) {
            require(!plain[i].transferFromPrevious && !common[i].transferFromPrevious &&
                    plain[i].selfHwhmCmPerAtm>0. && common[i].selfHwhmCmPerAtm<0.,
                    "Unmixed branch unexpectedly coupled or assigned the wrong width model");
            const auto& m=mixed[i];
            const auto source=std::find_if(lines.begin(),lines.end(),[&](const Line& l) {
                return l.wavenumberCm==m.wavenumberCm;
            });
            require(source!=lines.end() && m.massU==44.,"Lost CO2 line identity");
            const auto& t=*source;
            near(m.strengthKmPerMol,t.weight*IRKmPerMolFactor*fraction,1.e-13,"Isotope fraction applied incorrectly");
            near(m.selfHwhmCmPerAtm,rates.width(t.lowerJ,t.upperJ,t.lowerL,t.upperL),1.e-13,"Line-specific width");
            retained+=m.strengthKmPerMol;
            const auto prev=std::find_if(lines.begin(),lines.end(),[&](const Line& l) {
                return l.weight*IRKmPerMolFactor>=cutoff && l.lower==t.lower && l.upper==t.upper &&
                    l.lowerL==t.lowerL && l.upperL==t.upperL && l.lowerParity==t.lowerParity &&
                    l.upperParity==t.upperParity && l.lowerJ+2==t.lowerJ && l.upperJ+2==t.upperJ;
            });
            if(prev==lines.end()) require(!m.transferFromPrevious,"Coupled across branches or a missing J");
            else {
                ++links;
                require(i && mixed[i-1].wavenumberCm==prev->wavenumberCm,"Wrong CO2 ladder order");
                near(m.transferFromPrevious,rates.coupling(prev->lowerJ,prev->upperJ,t.lowerL,t.upperL),
                     1.e-13,"Incorrect branch transfer");
            }
        }
        require(links==14,"Unexpected number of connected CO2 lines");
        near(retained,expected,1.e-13,"CO2 branch assembly lost integrated strength");
        InfraredMeasurement p;
        p.pressureAtm=1.35;
        double real=0.,imaginary=0.;
        for(const auto& pole:InfraredPoles(mixed,p)) {
            require(pole.hwhmCm>0.,"Nondecaying relaxation mode");
            real+=pole.absorption;
            imaginary+=pole.dispersion;
        }
        near(real,expected,2.e-11,"CO2 line mixing changed the weighted area");
        require(std::abs(imaginary)<2.e-11*expected,"Uncancelled dispersive band tail");
        std::vector<InfraredLine> separate;
        AppendCO2Lines(separate,{{0,1,2,3,0,1,670.,1.,1,1}},44.,.9,0.,&rates,true,nullptr);
        AppendCO2Lines(separate,{{0,1,4,5,0,1,672.,1.,1,1}},45.,.1,0.,&rates,true,nullptr);
        require(!separate.back().transferFromPrevious,"Coupled different isotopologues");
    }

    // Independent integration against a unit normal. Narrow Doppler cores
    // and wider detector profiles are integrated in their own coordinates.
    template<class Function> double gaussian(Function f) {
        double sum=0.;
        constexpr int count=400;
        constexpr double step=18./count;
        for(int i=0;i<count;++i) {
            const double x=(i+.5)*step-9.;
            sum+=std::exp(-.5*x*x)*f(x);
        }
        return sum*step/std::sqrt(2.*std::numbers::pi);
    }

    void twoLines() {
        const std::vector<InfraredLine> lines{{669.96,1.4,44.,.12,0.},{670.13,.36,44.,.08,.045}};
        InfraredMeasurement p;
        p.temperatureK=temperature;
        p.pressureAtm=1.7;
        p.lorentzHwhmCmPerAtm=.51; // Explicit widths override this value.
        using Complex=std::complex<double>;
        constexpr Complex I(0.,1.);
        const auto& a=lines[0];
        const auto& b=lines[1];
        const auto direct=[&](double x) {
            // d^T [x - Omega + i W]^-1 d via a 2 by 2 adjugate.
            const Complex u(x-a.wavenumberCm,p.pressureAtm*a.selfHwhmCmPerAtm);
            const Complex v(x-b.wavenumberCm,p.pressureAtm*b.selfHwhmCmPerAtm);
            const Complex link=-I*(p.pressureAtm*b.transferFromPrevious);
            const double s=a.strengthKmPerMol,t=b.strengthKmPerMol;
            return (I*(s*v+t*u-2.*std::sqrt(s*t)*link)/(u*v-link*link)).real()/std::numbers::pi;
        };
        const auto poles=InfraredPoles(lines,p);
        require(poles.size()==2 && std::abs(poles.front().dispersion)>1.e-4,"Missing complex residues");
        const std::vector<double> x{670.33,669.9,669.96,670.03,670.13,669.5,750.};
        for(double q:x) {
            double absorption=0.;
            for(const auto& pole:poles)
                absorption+=(I*Complex(pole.absorption,pole.dispersion)/
                    Complex(q-pole.centerCm,pole.hwhmCm)).real()/std::numbers::pi;
            require(absorption>0.,"Negative mixed absorption");
            near(absorption,direct(q),2.e-10,"CO2 pressure response disagrees with direct matrix inverse");
        }
        // Rigid translation of this narrow pair at the mean Doppler width.
        // Per-pole widths differ by less than 0.02% of a 0.00053 cm^-1 sigma.
        const double doppler=.5*(a.wavenumberCm+b.wavenumberCm)/299792458.*
            std::sqrt(1.380649e-23*temperature/(44.*1.66053906892e-27));
        p.instrumentFwhmCm=.23;
        const double sigma=p.instrumentFwhmCm/std::sqrt(8.*std::log(2.));
        const auto thin=SampleInfrared(lines,x,p);
        for(std::size_t i=0;i<x.size();++i)
            near(thin[i],gaussian([&](double z){return direct(x[i]+std::hypot(sigma,doppler)*z);}),
                 2.e-7,"Mixed Voigt response disagrees with Gaussian integration");
        // Force grouping across distinct relaxation blocks. Their individual
        // 1/x dispersive wings must cancel even when poles are interleaved.
        std::vector<InfraredLine> blocks;
        std::vector<double> sum(x.size());
        for(int k=0;k<12;++k) {
            auto pair=lines;
            for(auto& line:pair) line.wavenumberCm+=.02*k;
            pair[0].selfHwhmCmPerAtm+=.004*k;
            blocks.insert(blocks.end(),pair.begin(),pair.end());
            const auto one=SampleInfrared(pair,x,p);
            for(std::size_t i=0;i<x.size();++i) sum[i]+=one[i];
        }
        p.jobs=2;
        const auto grouped=SampleInfrared(blocks,x,p);
        for(std::size_t i=0;i<x.size();++i)
            near(grouped[i],sum[i],1.e-10,"Grouping changed mixed absorption or distant wings");
        p.columnMolPerCm2=1.e-5; // column in cm per km is one
        const auto cell=SampleInfrared(lines,x,p);
        for(std::size_t i=0;i<3;++i) {
            const double transmitted=gaussian([&](double z) {
                return std::exp(-gaussian([&](double w){return direct(x[i]+sigma*z+doppler*w);}));
            });
            near(cell[i],-std::log10(transmitted),5.e-7,"Mixed gas saturation or detector convolution");
        }
        p.pressureAtm=0.;
        p.columnMolPerCm2=0.;
        auto independent=lines;
        independent[1].transferFromPrevious=0.;
        const auto none=SampleInfrared(independent,x,p),zero=SampleInfrared(lines,x,p);
        for(std::size_t i=0;i<x.size();++i) near(zero[i],none[i],1.e-12,"Transfer persisted at zero pressure");
    }

    void validation(const CO2CollisionRates& rates) {
        const std::atomic_bool stop{true};
        rejects<std::runtime_error>([&]{CO2SelfCollisions(temperature,rotorB,10,1,&stop);},"Collision cancellation");
        rejects<std::invalid_argument>([]{CO2SelfCollisions(0.,rotorB,10,1);},"Nonpositive temperature");
        rejects<std::invalid_argument>([]{CO2SelfCollisions(temperature,rotorB,10,1,nullptr,2);},"Invalid quadrature");
        std::vector<InfraredLine> lines{{670.,1.,44.,.1},{670.2,.5,44.,.1,.04}};
        const std::vector<Line> branch{{0,1,0,1,0,1,670.,1.,1,1}};
        rejects<std::runtime_error>([&]{AppendCO2Lines(lines,branch,44.,1.,0.,&rates,true,&stop);},
                                    "Line assembly cancellation");
        rejects<std::invalid_argument>([&]{AppendCO2Lines(lines,branch,44.,1.,0.,nullptr,true,nullptr);},
                                       "Line mixing without transfer rates");
        InfraredMeasurement p;
        p.pressureAtm=1.;
        rejects<std::runtime_error>([&]{InfraredPoles(lines,p,&stop);},"Relaxation pole cancellation");
        rejects<std::runtime_error>([&]{SampleInfrared(lines,{670.},p,&stop);},"Mixed absorption cancellation");
        rejects<std::invalid_argument>([&]{InfraredPoles({lines.back()},p);},"Transfer on first line");
        lines.back().massU=45.;
        rejects<std::invalid_argument>([&]{InfraredPoles(lines,p);},"Mixed isotopologues in one block");
        lines.back().massU=44.;
        lines.back().transferFromPrevious=.12;
        rejects<std::invalid_argument>([&]{InfraredPoles(lines,p);},"Nonpositive relaxation matrix");
    }
}

void RunCO2CollisionTests() {
    const auto rates=CO2SelfCollisions(temperature,rotorB,18,2);
    transfers(rates);
    nitrogenMixture(rates);
    branchBlocks(rates);
    twoLines();
    validation(rates);
}
