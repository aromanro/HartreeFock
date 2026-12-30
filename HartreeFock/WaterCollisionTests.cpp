#include "WaterCollisions.h"
#include "PropertyJob.h"
#include "Constants.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace {
    using namespace HartreeFock;
    constexpr double temperature=294.2, dipole=1.839447635846/DebyePerAtomicUnit;
    constexpr double mass=18.010565;
    constexpr int maxJ=4;
    const Eigen::Vector3d abc(27.62024588,14.51360251,9.27360879);

    void require(bool test,const char* message) {
        if(!test) throw std::runtime_error(message);
    }

    void near(double got,double expected,double tolerance,const char* message) {
        require(std::isfinite(got) && std::abs(got-expected)<=tolerance*std::abs(expected)+1.e-15,message);
    }

    template<class Exception=std::invalid_argument,class Action>
    void rejects(Action action,const char* message) {
        try { action(); }
        catch(const Exception&) { return; }
        throw std::runtime_error(message);
    }

    void transfers(const WaterCollisionRates& rates) {
        const auto parallel=WaterSelfCollisions(temperature,dipole,abc,1,maxJ,nullptr,8,2);
        const auto refined=WaterSelfCollisions(temperature,dipole,abc,1,maxJ,nullptr,12,1);
        constexpr int count=(maxJ+1)*(maxJ+1);
        require(rates.levels.size()==count && parallel.levels.size()==count && refined.levels.size()==count,
                "Incomplete water collision ladder");
        require(rates.capture>0.,"Missing water capture width");
        near(rates.capture,WaterCaptureWidth(temperature,dipole),1.e-13,"Water capture term");
        // Detailed balance uses the degeneracy of M. Proton spin weights
        // cancel because both states have the same exchange parity.
        const double kT=1.380649e-23*temperature/(6.62607015e-34*29979245800.);
        int pairs=0;
        for(int i=0;i<count;++i) {
            const auto& a=rates.levels[i];
            const auto& other=parallel.levels[i];
            // J*J + J + Ka - Kc has the parity of Ka + Kc.
            require(a.J==int(std::sqrt(i)) && a.parity==(i%2 ? -1 : 1),"Incorrect water state or spin parity");
            require(a.loss>0. && a.jumps.size()==other.jumps.size(),"Missing water collision channels");
            double loss=0.;
            for(const auto& jump:a.jumps) {
                const int t=jump.target;
                require(t>=0 && t<(maxJ+2)*(maxJ+2) && t!=i && (i+t)%2==0,
                        "Water transfer changes spin or has invalid target");
                require(jump.rate>=0. && std::isfinite(jump.amplitude),"Invalid water jump");
                loss+=jump.rate;
                const auto* concurrent=parallel.jump(i,t);
                require(concurrent,"Parallel water calculation lost a jump");
                near(concurrent->rate,jump.rate,1.e-12,"Water transfer depends on worker count");
                // Boundary targets have no stored reverse. A channel at
                // the dipole cutoff can also be thinned to zero.
                if(t>=count || jump.rate==0.) continue;
                const auto* reverse=rates.jump(t,i);
                require(reverse && reverse->rate>0.,"Missing reverse water jump");
                const auto& b=rates.levels[t];
                near(jump.rate/reverse->rate,(2.*b.J+1.)/(2.*a.J+1.)*std::exp((a.energyCm-b.energyCm)/kT),
                     2.e-9,"Water transfer violates detailed balance");
                ++pairs;
            }
            near(a.loss,loss,1.e-13,"Water loss differs from outgoing rate sum");
            near(other.loss,a.loss,1.e-12,"Water loss depends on worker count");
        }
        require(pairs>0 && !rates.jump(0,1),"Missing water transfers or forbidden spin conversion");
        require(std::abs(rates.width(0,2)-rates.width(5,9))>1.e-6,"Water widths are state independent");
        for(auto [i,j]:{std::pair{0,2},std::pair{1,5},std::pair{5,9}}) {
            near(rates.width(i,j),rates.capture+.5*(rates.levels[i].loss+rates.levels[j].loss),1.e-13,
                 "Incorrect water optical width");
            near(rates.width(i,j),refined.width(i,j),1.e-5,"Water width quadrature");
        }
    }

    void branches(const WaterCollisionRates& rates) {
        // Interleave P transitions 2_12 -> 1_01 and 3_03 -> 2_12 with
        // the reverse R pair, a para line and another vibrational band.
        const std::vector<RotationalLine> input{
            {0,3,2,0,1,1500.,1.,-1}, {0,1,0,1,0,1500.1,2.,1}, {0,1,2,0,1,1650.,3.,-1},
            {1,2,1,1,0,1500.3,4.,-1}, {0,2,1,1,0,1500.2,5.,-1}, {0,2,3,1,0,1650.2,6.,-1}};
        const auto mixed=WaterGasLines(input,mass,rates,true);
        const auto plain=WaterGasLines(input,mass,rates,false);
        require(mixed.size()==input.size() && plain.size()==input.size(),"Water line count");
        for(const auto& line:plain) require(!line.transferFromPrevious,"Unrequested water mixing");
        int links=0;
        double area=0.;
        for(std::size_t i=0;i<mixed.size();++i) {
            const auto& m=mixed[i];
            auto source=std::find_if(input.begin(),input.end(),[&](const auto& l){return l.wavenumberCm==m.wavenumberCm;});
            require(source!=input.end() && m.massU==mass,"Water line identity");
            const auto& l=*source;
            near(m.strengthKmPerMol,l.weight,1.e-14,"Water line strength changed");
            near(m.selfHwhmCmPerAtm,rates.width(l.lowerJ*l.lowerJ+l.lowerSublevel,l.upperJ*l.upperJ+l.upperSublevel),
                 1.e-13,"Water line assigned to wrong rotor state");
            area+=m.strengthKmPerMol;
            // Optical phases determine the sign of a transfer.
            if(std::abs(m.transferFromPrevious)<1.e-14) continue;
            require(i && std::isfinite(m.transferFromPrevious),"Invalid water coupling");
            const auto& previous=mixed[i-1];
            const auto lo=(std::min)(m.wavenumberCm,previous.wavenumberCm);
            const auto hi=(std::max)(m.wavenumberCm,previous.wavenumberCm);
            require((lo==1500. && hi==1500.2) || (lo==1650. && hi==1650.2),
                    "Water mixing crossed branches, spin species or vibrational bands");
            require(m.transferFromPrevious*m.transferFromPrevious<m.selfHwhmCmPerAtm*previous.selfHwhmCmPerAtm,
                    "Nonpositive water relaxation matrix");
            ++links;
        }
        require(links==2,"Expected coupled water P and R pairs");
        near(area,21.,1.e-14,"Lost water line strength");
        InfraredMeasurement p;
        p.temperatureK=temperature;
        const std::vector<double> grid{1499.9,1500.,1500.1,1500.2,1500.3,1650.,1650.1,1650.2};
        const auto zero=SampleInfrared(mixed,grid,p),reference=SampleInfrared(plain,grid,p);
        for(std::size_t i=0;i<grid.size();++i)
            near(zero.at(i),reference.at(i),1.e-12,"Water mixing at zero pressure");
        p.pressureAtm=1.;
        double real=0.,imaginary=0.;
        for(const auto& pole:InfraredPoles(mixed,p)) {
            require(pole.hwhmCm>0.,"Nondecaying water pole");
            real+=pole.absorption;
            imaginary+=pole.dispersion;
        }
        near(real,area,1.e-11,"Water mixing changed integrated absorption");
        require(std::abs(imaginary)<1.e-11*area,"Uncancelled water dispersion");
        const auto coupled=SampleInfrared(mixed,grid,p),uncoupled=SampleInfrared(plain,grid,p);
        double effect=0.;
        for(size_t i=0;i<grid.size();++i) {
            require(coupled[i]>0. && std::isfinite(coupled[i]),"Nonpositive water absorption");
            effect=(std::max)(effect,std::abs(coupled[i]-uncoupled[i]));
        }
        require(effect>1.e-5,"Water mixing did not change the spectrum at finite pressure");
        // Signed transfers are essential for interference. Reversing the
        // sign at fixed widths leaves poles invariant and changes residues.
        auto opposite=mixed;
        for(auto& l:opposite) l.transferFromPrevious*=-1.;
        const auto reversed=SampleInfrared(opposite,grid,p);
        require(std::abs(coupled.front()-reversed.front())>1.e-5,"Transfer phase lost in relaxation poles");
        const std::atomic_bool cancel{true};
        rejects<std::runtime_error>([&]{WaterGasLines(input,mass,rates,true,&cancel);},"Water mixing ignored cancellation");
        rejects([&]{WaterGasLines(input,0.,rates,true);},"Accepted zero water mass");
    }
}

void RunWaterCollisionTests() {
    auto options=WaterCellPreset();
    require(options.waterGrid && options.waterSelfWidth && options.waterStateWidths &&
            options.waterLineMixing,"Incomplete water gas-cell preset");
    ValidateInfraredOptions(options);
    for(auto field:{&InfraredOptions::waterGrid,&InfraredOptions::waterSelfWidth,&InfraredOptions::waterStateWidths}) {
        auto bad=options;
        bad.*field=false;
        rejects([&]{ ValidateInfraredOptions(bad); },"Accepted inconsistent water collision controls");
    }
    options.moleFraction=.75;
    rejects([&]{ValidateInfraredOptions(options);},"Used pure-water rates for a mixture");
    ValidateWaterCollisionTemperature(100.);
    ValidateWaterCollisionTemperature(1000.);
    for(double t:{99.,1001.,std::numeric_limits<double>::quiet_NaN()})
        rejects([&]{ValidateWaterCollisionTemperature(t);},"Invalid water collision temperature");
    for(int order:{3,21})
        rejects([&]{WaterSelfCollisions(temperature,dipole,abc,1,maxJ,nullptr,order);},"Invalid water quadrature");
    rejects([]{WaterSelfCollisions(temperature,dipole,abc,2,maxJ);},"Invalid water dipole axis");
    rejects([]{WaterSelfCollisions(temperature,dipole,abc,1,-1);},"Negative water J cutoff");
    rejects([]{WaterSelfCollisions(temperature,0.,abc,1,maxJ);},"Zero water dipole");
    const std::atomic_bool cancel{true};
    rejects<std::runtime_error>([&]{WaterSelfCollisions(temperature,dipole,abc,1,maxJ,&cancel);},
                                "Water collisions ignored cancellation");
    const auto rates=WaterSelfCollisions(temperature,dipole,abc,1,maxJ,nullptr,8,1);
    transfers(rates);
    branches(rates);
}
