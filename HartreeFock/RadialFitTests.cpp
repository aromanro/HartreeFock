#include "Vibrations.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
    using namespace HartreeFock;

    void require(bool test, const char* message)
    {
        if (!test) throw std::runtime_error(message);
    }

    template<class Action>
    void reject(Action action)
    {
        try { action(); }
        catch (const std::invalid_argument&) { return; }
        catch (const std::runtime_error&) { return; }
        throw std::runtime_error("Invalid or cancelled radial fit succeeded.");
    }
}

void runRadialFitTests()
{
    using namespace HartreeFock;
    constexpr int levels = 3, maxJ = 8;
    constexpr double mass = 1000., cm = Spectral::wavenumberPerHartree;
    DiatomicCurve curve;
    curve.radiiBohr = Eigen::VectorXd::LinSpaced(61,1.,7.);
    curve.lowerHartree = .05 * (curve.radiiBohr.array()-4.).square() - 3.;
    // A fit needs only the potential. Fix the v=0 origin and verify every
    // term against independent DVR solves, including the unpopulated shells.
    const auto fit = FitRadialConstants(curve,mass,levels,maxJ);
    require(fit.maxJ == maxJ && fit.levels.size() == levels && fit.levels[0].originCm == 0. &&
        std::abs(fit.levels[1].originCm-.01*cm) < 1.e-6, "Incorrect radial band origin or J range.");
    Eigen::MatrixXd terms(maxJ+1,levels);
    for (int j=0; j<=maxJ; ++j) {
        const auto shell = SolveRadial(curve.radiiBohr,curve.lowerHartree,mass,levels,j);
        terms.row(j) = shell.energiesHartree.transpose();
    }
    terms.array() -= double(terms(0,0));
    terms *= cm;
    const auto minimal = FitRadialConstants(curve,mass,levels,2);
    for (int v=0; v<levels; ++v) {
        // J=1 and 2 give E1-E0 = 2B-4D and E2-E0 = 6B-36D.
        const double delta = terms(1,v)-terms(0,v);
        const double d = (3.*delta-(terms(2,v)-terms(0,v)))/24.;
        require(std::abs(minimal.levels[v].dCm-d) < 1.e-10 &&
            std::abs(minimal.levels[v].bCm-(delta/2.+2.*d)) < 1.e-10,
            "Incorrect fitted B or centrifugal distortion sign.");
        const auto& level = fit.levels[v];
        double sum = 0., largest = 0., linear = 0., quadratic = 0.;
        for (int j=0; j<=maxJ; ++j) {
            const double error = level.termCm(j)-terms(j,v);
            const double x = j*(j+1.);
            sum += error*error;
            largest = (std::max)(largest,std::abs(error));
            linear += error*x;
            quadratic += error*x*x;
        }
        require(level.bCm > 0. && level.dCm > 0. && largest < .02 &&
            std::abs(level.maxErrorCm-largest) < 1.e-9 &&
            std::abs(level.rmsCm-std::sqrt(sum/(maxJ+1))) < 1.e-9 &&
            std::abs(linear) < 1.e-7 && std::abs(quadratic) < 1.e-5,
            "Radial least-squares residuals or error statistics.");
    }

    curve.permanentDipole = curve.radiiBohr.array()-4.;
    // At very low positive T the spectrum has already converged long
    // before J=800, whose centrifugal potential puts the minimum outside
    // this box. Unpopulated shells must not invalidate the cold spectrum.
    for (double even : {0.,1.}) {
        RadialDiagnostics d;
        const auto cold=RadialInfrared(curve,mass,levels,2,1,0.,nullptr,even,1.);
        const auto frozen=RadialInfrared(curve,mass,levels,2,800,1.e-6,nullptr,even,1.,&d);
        require(frozen.size()==cold.size() && d.jCheckComplete && d.nextJRatio==0. && d.nextVRatio==0.,
            "Unpopulated radial shells invalidated an effectively zero-temperature spectrum.");
        for (size_t i=0;i<cold.size();++i)
            require(frozen[i].energyHartree==cold[i].energyHartree &&
                std::abs(frozen[i].weight-cold[i].weight)<1.e-16, "Cold radial intensity changed with J cutoff.");
    }
    for (double t : {0.,1.e-6,1500.}) for (double odd : {0.,3.}) {
        RadialFit shared;
        RadialDiagnostics a,b;
        const auto direct = RadialInfrared(curve,mass,levels,2,maxJ-1,t,nullptr,1.,odd,&a);
        const auto compared = RadialInfrared(curve,mass,levels,2,maxJ-1,t,nullptr,1.,odd,&b,&shared);
        require(!compared.empty() && direct.size() == compared.size() &&
            a.nextJRatio == b.nextJRatio && a.nextVRatio == b.nextVRatio &&
            a.nextLevelWeight == b.nextLevelWeight && a.includedWeight == b.includedWeight &&
            a.secondLevelWeight == b.secondLevelWeight &&
            a.jCheckComplete == b.jCheckComplete && a.levelCheckComplete == b.levelCheckComplete,
            "Fitting modified the radial populations or cutoff diagnostics.");
        require(shared.maxJ == maxJ && shared.levels.size() == levels, "Population limited the fit range.");
        for (int v=0; v<levels; ++v)
            require(std::abs(shared.levels[v].termCm(maxJ)-fit.levels[v].termCm(maxJ)) < 1.e-9,
                "Spin weights or temperature changed the effective constants.");
        for (size_t i=0; i<compared.size(); ++i) {
            const auto& line = compared[i];
            const double predicted = shared.transitionCm(line.lowerV,line.upperV,line.lowerJ,line.upperJ);
            require(line.energyHartree == direct[i].energyHartree && line.weight == direct[i].weight &&
                std::abs(predicted-line.energyHartree*cm) < .04, "Fitted and exact P/R line positions.");
        }
    }
    reject([&]{ FitRadialConstants(curve,mass,levels,1); });
    reject([&]{ FitRadialConstants(curve,mass,levels,10002); });
    reject([&]{ FitRadialConstants(curve,mass,0,maxJ); });
    reject([&]{ fit.transitionCm(0,1,maxJ,maxJ+1); });
    reject([&]{ fit.transitionCm(0,1,1,1); });
    reject([&]{ fit.transitionCm(0,levels,0,1); });
    std::atomic_bool stop{true};
    reject([&]{ FitRadialConstants(curve,mass,levels,maxJ,&stop); });
    RadialFit saved = fit;
    reject([&]{ RadialInfrared(curve,mass,levels,1,0,0.,nullptr,1.,1.,nullptr,&saved); });
    require(saved.maxJ == maxJ, "Failed fit overwrote accepted spectroscopic constants.");
}
