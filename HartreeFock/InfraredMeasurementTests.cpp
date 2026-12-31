#include "InfraredMeasurement.h"

#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    const InfraredLine line{2300.,1.,44.};

    void near(double got,double expected,double tolerance,const char* message)
    {
        if (!(std::abs(got-expected)<=tolerance*std::abs(expected))) throw std::runtime_error(message);
    }

    void dopplerAndInstrument()
    {
        const double peak=SampleInfrared({line},{2300.})[0];
        const double sigma=.0018144447259607034; // 296 K, 44 u, 2300 cm^-1
        near(peak,1./(sigma*std::sqrt(2.*std::numbers::pi)),1.e-13,"Doppler peak");
        near(SampleInfrared({{2300.,1.,11.}},{2300.})[0],.5*peak,1.e-13,"Doppler mass dependence");
        InfraredMeasurement p;
        p.temperatureK*=4.;
        near(SampleInfrared({line},{2300.},p)[0],.5*peak,1.e-13,"Doppler temperature dependence");
        p.instrumentFwhmCm=2.;
        std::vector<double> grid;
        for (int i=-1000; i<=1000; ++i) grid.push_back(2300.+.01*i);
        const auto band=SampleInfrared({line,{2301.,2.,45.}},grid,p);
        double area=0.;
        for (double v:band) area+=v*.01;
        near(area,3.,1.e-12,"Gaussian instrument changed band area");
    }

    void pressureProfiles()
    {
        // Independent high-precision reference via Re[exp(-z²) erfc(-iz)]
        // divided by sigma sqrt(2 pi), z = (offset + i gamma)/(sigma sqrt(2)).
        InfraredMeasurement p;
        p.pressureAtm=.5;
        p.lorentzHwhmCmPerAtm=.002;
        auto v=SampleInfrared({line},{2300.,2300.005,2300.052,2400.},p);
        near(v[0],148.8352463444644,1.e-11,"Voigt center");
        near(v[1],21.17088878972903,2.e-10,"Voigt core");
        near(v[2],.11810671532089415,2.e-11,"Voigt wing");
        near(v[3],3.183098864663425e-8,1.e-12,"Voigt far wing");
        p.lorentzHwhmCmPerAtm=.14;
        near(SampleInfrared({line},{2300.},p)[0],4.544234998917114,1.e-11,"Collision-dominated center");
        p.instrumentFwhmCm=4.;
        near(SampleInfrared({line},{2301.},p)[0],.19226537642276216,1.e-11,"Instrument-broadened Voigt");

        const std::vector<double> grid{3000.,1300.,2301.,2299.};
        std::vector<InfraredLine> many;
        std::vector<double> sum(grid.size());
        for (int k=0; k<120; ++k) {
            many.push_back({2297.+.05*k,1.+k,44.+k%3});
            const auto one=SampleInfrared({many.back()},grid,p);
            for (std::size_t j=0; j<grid.size(); ++j) sum[j]+=one[j];
        }
        const auto grouped=SampleInfrared(many,grid,p);
        for (std::size_t j=0; j<grid.size(); ++j)
            near(grouped[j],sum[j],1.e-11,"Grouped pressure wings");
    }

    void nearlyCoincidentPoles()
    {
        using C=std::complex<double>;
        InfraredMeasurement p;
        p.pressureAtm=1.;
        // A remote line and an unresolved doublet in the same block.
        // Their width difference vanishes and their transfer is tiny.
        for(double split:{0.,1.e-10}) for(double rate:{1.e-9,1.e-14}) {
            const std::vector<InfraredLine> lines{
                {2204.,.5,30.,.12},{2300.,.9,30.,.1,rate},{2300.+split,1.3,30.,.1,rate}};
            const auto poles=InfraredPoles(lines,p);
            C area=0.;
            for(const auto& l:poles) area+=C(l.absorption,l.dispersion);
            if(!(std::abs(area-2.7)<1.e-12)) throw std::runtime_error("Unresolved lines lost intensity.");
            for(double x:{2204.,2299.95,2300.,2300.15}) {
                // Evaluate d^T(x-H)^-1 d directly by eliminating the two
                // outer rows. The larger link is small but still measurable.
                const C u(x-2204.,.12), v(x-2300.,.1), w(x-lines[2].wavenumberCm,.1);
                const C link(0.,-rate);
                const C d=std::sqrt(.9)-link*(std::sqrt(.5)/u+std::sqrt(1.3)/w);
                const C direct=.5/u+1.3/w+d*d/(v-link*link*(1./u+1./w));
                C mixed=0.;
                for(const auto& l:poles)
                    mixed+=C(l.absorption,l.dispersion)/C(x-l.centerCm,l.hwhmCm);
                if(!(std::abs(mixed-direct)<1.e-10*std::abs(direct)))
                    throw std::runtime_error("Unresolved lines disagree with the direct relaxation response.");
            }
        }
    }

    void transmission()
    {
        InfraredMeasurement p;
        p.columnMolPerCm2=1.e-5;
        const auto density=SampleInfrared({line},{2300.});
        near(SampleInfrared({line},{2300.},p)[0],density[0]/std::numbers::ln10,1.e-13,"Beer-Lambert units");
        p.instrumentFwhmCm=1.;
        auto a=SampleInfrared({line},{2300.1,2300.,2299.9,100.,2300.},p);
        // Integral of 1-exp(-G_doppler) against the instrument Gaussian,
        // evaluated independently in units of the Doppler standard deviation.
        near(a[1],.005118404820532769,2.e-7,"Convolve transmission before taking absorbance");
        near(a[0],a[2],1.e-10,"Instrument symmetry");
        near(a[3],0.,0.,"Empty sample window");
        near(a[4],a[1],0.,"Duplicate detector pixels");
        const auto twice=SampleInfrared({line,line},{2300.},p)[0];
        if (!(a[1]<twice && twice<2.*a[1])) throw std::runtime_error("Overlapping lines must saturate together.");
        near(twice,SampleInfrared({{2300.,2.,44.}},{2300.},p)[0],1.e-12,"Coincident line opacity");
        p.gridStepCm=.0002;
        near(SampleInfrared({line},{2300.},p)[0],a[1],2.e-7,"Convergence of Doppler integration");
        p.gridStepCm=0.;
        p.pressureAtm=1.;
        p.lorentzHwhmCmPerAtm=.07;
        p.columnMolPerCm2=0.;
        const double thin=SampleInfrared({line},{2300.},p)[0];
        p.columnMolPerCm2=1.e-24;
        near(SampleInfrared({line},{2300.},p)[0],1.e-19*thin/std::numbers::ln10,1.e-10,"Thin transmission limit");
    }

    void triangularResponse()
    {
        InfraredMeasurement p;
        p.pressureAtm=1.;
        p.lorentzHwhmCmPerAtm=.07;
        p.columnMolPerCm2=1.e-5;
        // Independent, direct convolution of the saturated transmitted flux.
        // Use the same +/-500 cm^-1 window as the FFT for the central sample.
        std::vector<double> x;
        for(int i=-50000;i<=50000;++i) x.push_back(2300.+i*.01);
        const auto raw=SampleInfrared({line},x,p);
        double absorbed=0.;
        for(std::size_t i=0;i<x.size();++i) {
            const double a=std::numbers::pi*(x[i]-2300.);
            const double sinc=a ? std::sin(a)/a : 1.;
            absorbed-=.01*sinc*sinc*std::expm1(-std::numbers::ln10*raw[i]);
        }
        p.triangularResolutionCm=1.;
        const auto y=SampleInfrared({line},{2300.5,2300.,2299.5},p);
        near(y[1],-std::log10(1.-absorbed),2.e-10,"FTIR convolution after saturation");
        near(y[0],y[2],2.e-10,"FTIR symmetry");
        p.instrumentFwhmCm=1.;
        try { SampleInfrared({line},{2300.},p); }
        catch(const std::invalid_argument&) { return; }
        throw std::runtime_error("Accepted two IR instrument responses.");
    }

    void validation()
    {
        auto rejects=[](InfraredLine l,double x,InfraredMeasurement p) {
            try { SampleInfrared({l},{x},p); }
            catch (const std::invalid_argument&) { return; }
            throw std::runtime_error("Invalid infrared measurement accepted.");
        };
        rejects({2300.,1.,0.},2300.,{});
        rejects({2300.,-1.,44.},2300.,{});
        rejects(line,std::numeric_limits<double>::quiet_NaN(),{});
        rejects(line,2300.,{0.});
        rejects(line,2300.,{296.,-1.});
        rejects(line,2300.,{296.,1.,.07,-1.});
        near(SampleInfrared({},{2300.})[0],0.,0.,"Empty IR line list");
        const std::atomic_bool cancel{true};
        try { SampleInfrared({line},{2300.},{},&cancel); }
        catch(const std::runtime_error&) { return; }
        throw std::runtime_error("Infrared measurement ignored cancellation.");
    }

    void parallelSampling() {
        std::vector<double> x;
        for(int i=0;i<1650;++i) x.push_back(2280.+.02*i);
        const std::vector<InfraredLine> lines{line,{2300.01,.8,45.}};
        for(int instrument=0;instrument<=3;++instrument) {
            InfraredMeasurement p;
            p.columnMolPerCm2=.00001;
            p.pressureAtm=1.;
            p.lorentzHwhmCmPerAtm=instrument==3?.04:.08;
            if(instrument==1) p.instrumentFwhmCm=1.;
            if(instrument>=2) p.triangularResolutionCm=1.;
            const auto one=SampleInfrared(lines,x,p);
            p.jobs=4;
            bool finished=false;
            p.progress=[&](const std::string&,std::size_t done,std::size_t tasks) {
                if(tasks && done==tasks) finished=true;
            };
            const auto many=SampleInfrared(lines,x,p);
            if(!finished || one!=many) throw std::runtime_error("Worker count changed the infrared measurement or lost progress.");
        }
    }
}

void RunInfraredMeasurementTests()
{
    dopplerAndInstrument();
    pressureProfiles();
    nearlyCoincidentPoles();
    transmission();
    triangularResponse();
    parallelSampling();
    validation();
}
