#include "PropertyJob.h"
#include <filesystem>
#include <iostream>
#include <limits>
#include <sstream>

namespace {
    void darkBand(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        std::istringstream input("2\nH2\nH 0 0 0\nH 0 0 1.4\n");
        PropertyJob j;
        j.task=PropertyTask::Infrared;
        j.surface.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr);
        j.derivatives.hessian=j.derivatives.dipoleJacobian=DerivativeMethod::Analytical;
        auto data=CalculateProperties(j);
        // Simulate a residual at roundoff scale in a symmetry-forbidden stretch.
        data.derivatives->dipoleJacobian(2,5)+=1.e-12;
        const auto sticks=PresentProperties(data,{});
        if (sticks.lines.size()!=1 || !(sticks.lines.front().weight>0.) || !sticks.plot.points.empty())
            throw std::runtime_error("A numerical H2 dipole residual fills the entire IR plot.");
        PropertyDisplay profile;
        profile.profile=Spectral::ElectronicSpectrum::LineShape::Gaussian;
        const auto smooth=PresentProperties(data,profile);
        if (smooth.lines.size()!=1 || !smooth.plot.points.empty())
            throw std::runtime_error("Spurious broadened IR intensity for a dark band.");
        profile.irNoiseFloor=0.;
        if(PresentProperties(data,profile).plot.points.empty())
            throw std::runtime_error("The raw IR display override had no effect.");
    }

    void radialEmission(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        PropertyJob j;
        j.task=PropertyTask::RadialEmission;
        j.surface.method=PostHFMethod::CIS;
        j.levels=2;
        std::istringstream input("2\nLiH\nLi 0 0 0\nH 0 0 3\n");
        j.surface.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr);
        // Check resolution and domain independently on the tracked potentials.
        for (const auto& grid : {Eigen::Vector3d(1.5,6.,81.),Eigen::Vector3d(1.5,6.,161.),
                                 Eigen::Vector3d(1.275,7.575,113.)}) {
            j.radiiBohr=Eigen::VectorXd::LinSpaced(int(grid[2]),grid[0],grid[1]);
            const auto result=CalculateProperties(j);
            const auto out=PresentProperties(result,{});
            if (out.lines.size()!=4 || !(result.curve->stateOverlap.minCoeff()>.99) ||
                !(std::abs(out.lines.front().energyHartree-.1651637453)<1.e-8) ||
                !(std::abs(out.lines.front().weight-19252548.)<2.))
                throw std::runtime_error("Tracked LiH radial origin or rate failed to converge.");
            PropertyDisplay d;
            d.levels=2;
            d.upperLevels=1;
            auto cold=PresentProperties(result,d);
            if(cold.lines.size()!=2 || !(std::abs(cold.lines[0].weight/out.lines[0].weight-1.)<1.e-12) ||
               cold.report.find("Lower levels 2   upper levels 1")==std::string::npos ||
               result.curve->matchedRoots.size()!=j.radiiBohr.size())
                throw std::runtime_error("Independent radial level limits or matched root history");
            d.observable=Observation::Absorption;
            auto up=PresentProperties(result,d);
            if(up.lines.size()!=1 || !up.bands || !(up.lines.front().weight>0.) ||
               !(std::abs(up.bands->totalEmission-cold.bands->totalEmission)<1.e-6) ||
               up.ordinate!="Oscillator strength")
                throw std::runtime_error("Cold radial absorption or paired emission total");
            d.upperLevels=2;
            d.profile=Spectral::ElectronicSpectrum::LineShape::Gaussian;
            d.widthCm=150.;
            auto paired=PresentProperties(result,d);
            if(!paired.bands->maxima || !paired.bands->maxima->shiftCm ||
                !paired.bands->cutoffChangeCm || paired.lines.size()!=2)
                throw std::runtime_error("Radial peak comparison or cutoff check");
            d.upperLevels=0;
            try { PresentProperties(result,d); }
            catch(const std::invalid_argument&) { continue; }
            throw std::runtime_error("Accepted zero upper levels on a replot");
        }
    }

    void waterBands(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        std::istringstream input("3\nH2O\nO 0 0 0\nH .1 1.3 -1.2\nH .4 -1.5 -1.1\n");
        PropertyJob j;
        j.task=PropertyTask::Relaxation;
        j.surface.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr);
        j.surface.method=PostHFMethod::CIS;
        j.surface.root=5; // a bright, bound multimode test in this finite basis
        j.derivatives.extrapolate=true;
        j.mixModes=true;
        auto raw=CalculateProperties(j);
        const auto& r=*raw.relaxation;
        const auto& a=r.ground.point;
        const auto& b=r.excited.point;
        if(!r.ground.converged || !r.excited.converged || r.groundModes.frequenciesCm.size()!=3 ||
            r.excitedModes.frequenciesCm.size()!=3 || !(r.groundModes.frequenciesCm.minCoeff()>0.) ||
            !(r.excitedModes.frequenciesCm.minCoeff()>0.) || !r.gaps.zeroZero ||
            !(std::abs(*r.gaps.zeroZero-.60429450)<2.e-6 && std::abs(r.gaps.relaxation-.28992935)<2.e-6))
            throw std::runtime_error("Water relaxation, 0-0 energy or vibrational frequencies");
        SurfaceSpec lower=j.surface;
        lower.method.reset();
        const Eigen::Vector4d stored(a.totalHartree,r.excitedAtGround.totalHartree,
                                     r.groundAtExcitedHartree,b.totalHartree);
        const Eigen::Vector4d independent(EvaluateSurface(lower,a.coordinates).totalHartree,
            EvaluateSurface(j.surface,a.coordinates).totalHartree,
            EvaluateSurface(lower,b.coordinates).totalHartree,EvaluateSurface(j.surface,b.coordinates).totalHartree);
        if(!((stored-independent).cwiseAbs().maxCoeff()<1.e-7))
            throw std::runtime_error("Water energies disagree with separate calculations at the two minima");

        raw.job.surface.maxIterations=0;
        const auto initial=PresentProperties(raw,{});
        if(!initial.bands || !(std::abs(initial.bands->emissionProbability-.06613968)<1.e-5) ||
            initial.report.find("low vibrational coverage")==std::string::npos ||
            initial.report.find("Vertical relaxation estimate")==std::string::npos ||
            initial.report.find("Requested root 5")==std::string::npos || initial.bands->maxima)
            throw std::runtime_error("Water cutoff warning, root or vertical relaxation estimate");
        PropertyDisplay d;
        d.observable=Observation::Absorption;
        const auto up=PresentProperties(raw,d);
        const auto row=FranckCondonFactors(*r.transform,0,j.maxQuanta);
        if(!r.absorptionFactors.isApprox(row.factors.row(0).transpose()) ||
            r.absorptionFactors.isApprox(r.factors->factors.col(0)) ||
            up.report.find("Franck-Condon factors for absorption from v=0")==std::string::npos ||
            initial.report.find("Franck-Condon factors for emission from v'=0")==std::string::npos)
            throw std::runtime_error("Wrong Franck-Condon progression for the displayed water band");
        d.observable=Observation::Photons;
        d.maxQuanta=36;
        const auto medium=PresentProperties(raw,d);
        d.maxQuanta=48;
        d.stickThreshold=1.e20;
        const auto high=PresentProperties(raw,d);
        if(!high.plot.points.empty() || !(high.bands->emissionProbability>.99999 &&
            std::abs(medium.bands->totalEmission/high.bands->totalEmission-1.)<.001 &&
            std::abs(high.bands->totalEmission/3.959046e9-1.)<.001) ||
            !(high.bands->totalEmission>6.*initial.bands->totalEmission) || r.maxQuanta!=6)
            throw std::runtime_error("Water rate convergence, display filtering or cutoff replot");
        d.maxQuanta=100;
        bool rejected=false;
        try { PresentProperties(raw,d); } catch(const std::length_error&) { rejected=true; }
        if(!rejected || PresentProperties(raw,{}).report!=initial.report)
            throw std::runtime_error("Oversized quantum table accepted or saved result damaged");

        std::istringstream large("8\nH8\nH 0 0 0\nH 0 0 1\nH 0 1 0\nH 0 1 1\n"
                                 "H 1 0 0\nH 1 0 1\nH 1 1 0\nH 1 1 1\n");
        j.surface.molecule=ReadXYZ(large,basis,GeometryUnit::Bohr);
        j.surface.maxIterations=0; // the size check must run first
        try { CalculateProperties(j); } catch(const std::length_error&) { return; }
        throw std::runtime_error("18-mode Duschinsky table should exceed the preflight limit");
    }

    void isotopeRelaxation(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        PropertyJob job;
        job.task=PropertyTask::Relaxation;
        job.surface.method=PostHFMethod::CIS;
        job.surface.seedFromAnchor=true;
        job.maxQuanta=4;
        std::istringstream input("2\nLiH\nLi 0 0 0\nH 0 0 3\n");
        job.surface.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr);
        for (bool mix : {false,true}) {
            job.mixModes=mix;
            auto result=CalculateProperties(job);
            result.job.surface.maxIterations=0; // A replot must not depend on a working SCF.
            const auto& original=*result.relaxation;
            const double origin=*original.gaps.zeroZero;
            PropertyDisplay display;
            display.observable=Observation::Photons;
            display.massesU=2.*original.groundModes.massesU;
            const auto isotope=PresentProperties(result,display);
            // Uniform mass doubling divides both ZPEs and the line spacing by sqrt(2).
            const double expected=original.gaps.adiabatic+(origin-original.gaps.adiabatic)/std::sqrt(2.);
            if (isotope.lines.size()!=5 || original.lines.size()!=5 ||
                !(std::abs(isotope.lines[0].energyHartree-expected)<1.e-10) ||
                !(std::abs(isotope.lines[1].energyHartree-expected+
                    (origin-original.lines[1].energyHartree)/std::sqrt(2.))<1.e-10) ||
                original.lines[0].weight==isotope.lines[0].weight ||
                isotope.report.find("Isotope masses (u)")==std::string::npos ||
                isotope.report.find("Excited Cartesian Hessian")==std::string::npos ||
                (isotope.report.find("Franck-Condon factors")!=std::string::npos)!=mix)
                throw std::runtime_error("Isotope replot of two-surface emission failed");
            display.observable=Observation::Power;
            const auto power=PresentProperties(result,display);
            if(power.lines.size()!=isotope.lines.size() ||
                power.lines[0].weight!=isotope.lines[0].weight*isotope.lines[0].energyHartree ||
                PresentProperties(result,{}).lines.at(0).energyHartree!=origin)
                throw std::runtime_error("Isotope replot changed original emission or power units");
            display.profile=Spectral::ElectronicSpectrum::LineShape::Gaussian;
            display.widthCm=250.;
            display.maxQuanta=8;
            display.observable=Observation::Absorption;
            const auto abs=PresentProperties(result,display);
            display.observable=Observation::Photons;
            const auto rate=PresentProperties(result,display);
            if(abs.lines.size()!=9 || rate.lines.size()!=9 ||
               !(abs.lines[1].energyHartree>abs.lines[0].energyHartree &&
                 rate.lines[1].energyHartree<rate.lines[0].energyHartree) ||
               !abs.bands->maxima || !abs.bands->maxima->shiftCm ||
               abs.bands->maxima->shiftCm!=rate.bands->maxima->shiftCm ||
               abs.report.find("Peak-to-peak Stokes shift")==std::string::npos)
                throw std::runtime_error("Isotope and cutoff replot of paired LiH bands");
            auto savedPower=result;
            savedPower.relaxation->radiantPower=true;
            for(auto& line:savedPower.relaxation->lines) line.weight*=line.energyHartree;
            const auto back=PresentProperties(savedPower,display);
            if(std::abs(back.bands->totalEmission/rate.bands->totalEmission-1.)>1.e-12)
                throw std::runtime_error("Power-weighted relaxation failed to recover photon rate");
            display.observable=Observation::Absorption;
            if(std::abs(PresentProperties(savedPower,display).bands->totalEmission/rate.bands->totalEmission-1.)>1.e-12)
                throw std::runtime_error("Absorption comparison used power instead of photon rate");
            display.observable=Observation::Power;
            if(PresentProperties(savedPower,display).lines[0].weight!=rate.lines[0].weight*rate.lines[0].energyHartree)
                throw std::runtime_error("Power conversion applied twice");
            display.massesU[1]=-1.;
            try { PresentProperties(result,display); }
            catch (const std::invalid_argument&) { continue; }
            throw std::runtime_error("Accepted invalid isotope mass for emission");
        }
    }

    void ionicReplot(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        PropertyJob job;
        job.task=PropertyTask::RadialIR;
        job.surface.restricted=false;
        job.surface.addAsymmetry=false;
        job.surface.initialGuess=0.; // the core Hamiltonian is exact for H2+
        std::istringstream input("2\nH2+\nH 0 0 3\nH 0 0 5\n");
        job.surface.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr,1,0);
        job.radiiBohr=Eigen::VectorXd::LinSpaced(51,.6,5.6);
        job.massesU=Eigen::Vector2d(1.,2.);
        job.levels=2;
        job.maxJ=0;
        auto ion=CalculateProperties(job);
        const auto& r=job.radiiBohr;
        // Net charge +1 at the geometric midpoint and COM at 2R/3.
        if (!((ion.curve->permanentDipole+r/6.).norm()<1.e-8))
            throw std::runtime_error("Ionic dipoles use an incorrect origin or sign");
        // Add an asymmetric test contribution so the squared line strength
        // distinguishes a mass swap from leaving the old origin in place.
        ion.curve->permanentDipole+=r/12.;
        const auto a=PresentProperties(ion,{});
        PropertyDisplay swap;
        swap.massesU=Eigen::Vector2d(2.,1.);
        const auto b=PresentProperties(ion,swap);
        if (a.lines.size()!=1 || b.lines.size()!=1 || !(a.lines[0].weight>0.) ||
            !(std::abs(b.lines[0].weight/a.lines[0].weight-9.)<1.e-7) ||
            !((ion.curve->permanentDipole+r/12.).norm()<1.e-8))
            throw std::runtime_error("Ionic mass swap did not transform the retained dipole");
    }
}

void runPropertyTests(const std::filesystem::path& sto) {
    using namespace HartreeFock;
    Chemistry::Basis basis;
    basis.Load(sto.string());
    darkBand(basis);
    PropertyJob job;
    auto& spec=job.surface;
    std::istringstream input("2\nLiH\nLi 0 0 0\nH 0 0 3\n");
    spec.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr);
    std::istringstream exported("\xef\xbb\xbf"+GeometryXYZ(spec.molecule,GeometryUnit::Angstrom));
    const auto copy=ReadXYZ(exported,basis,GeometryUnit::Angstrom);
    if(!(CoordinatesBohr(copy)-CoordinatesBohr(spec.molecule)).isZero(1.e-12))
        throw std::runtime_error("Geometry export changed coordinates.");
    job.task=PropertyTask::Infrared;
    job.derivatives.hessian=job.derivatives.dipoleJacobian=DerivativeMethod::Analytical;
    {
        auto bad=job;
        bad.surface.method=PostHFMethod::MP2;
        bad.derivatives.gradient=DerivativeMethod::Numerical;
        bool rejected=false;
        try { CalculateProperties(bad,nullptr,[](const auto&) {
            throw std::runtime_error("Started an optimization with unsupported final derivatives");
        }); }
        catch(const std::invalid_argument&) { rejected=true; }
        if(!rejected) throw std::runtime_error("MP2 accepted an analytical Hessian");
        bad.surface.molecule.atoms[0].Z=0;
        rejected=false;
        try { GeometryXYZ(bad.surface.molecule,GeometryUnit::Bohr); }
        catch(const std::invalid_argument&) { rejected=true; }
        if(!rejected) throw std::runtime_error("Invalid XYZ atom exported");
    }
    const auto ir=CalculateProperties(job);
    PropertyDisplay display;
    const auto first=PresentProperties(ir,display);
    display.massesU=2.*IsotopeMasses(ir.geometry);
    auto isotope=PresentProperties(ir,display);
    if(first.lines.size()!=1 || isotope.lines.size()!=1 || !(first.lines.front().weight>0.) ||
       std::abs(isotope.lines.front().energyHartree*std::sqrt(2.)-first.lines.front().energyHartree)>1.e-10)
        throw std::runtime_error("IR property result or mass-only replot failed.");
    display.resolveRotation=true;
    display.temperatureK=295.;
    auto rotational=PresentProperties(ir,display);
    if(rotational.plot.points.size()<4 || rotational.report.find("   R   0,")==std::string::npos ||
        rotational.report.find("   P   1,")==std::string::npos)
        throw std::runtime_error("Missing rotational structure");
    display.stickThreshold=1.e10;
    const auto hidden=PresentProperties(ir,display);
    if(!hidden.plot.points.empty() || hidden.lines.size()!=rotational.lines.size())
        throw std::runtime_error("Stick threshold changed physical lines.");
    display.stickThreshold=0.;
    display.groupingCm=1.e6;
    const auto merged=PresentProperties(ir,display);
    if(merged.plot.points.size()!=1 || merged.lines.size()!=rotational.lines.size())
        throw std::runtime_error("Stick grouping should affect the display only.");
    display={};
    job.task=PropertyTask::SpinOrbit;
    spec.method=PostHFMethod::CIS;
    const auto soc=CalculateProperties(job);
    const auto absorption=PresentProperties(soc,display);
    display.populations.assign(soc.soc->totalHartree.size(),1.);
    display.observable=Observation::Photons;
    auto photons=PresentProperties(soc,display);
    display.populations.assign(soc.soc->totalHartree.size(),std::numeric_limits<double>::max());
    if(PresentProperties(soc,display).report!=photons.report)
        throw std::runtime_error("Rescaling populations changed the spectrum");
    display.observable=Observation::Power;
    auto power=PresentProperties(soc,display);
    if(absorption.plot.points.empty() || photons.plot.points.empty() || power.plot.points.empty())
        throw std::runtime_error("Missing mixed transition spectrum");
    if(absorption.report.find("Spin-free parent   2S") == std::string::npos)
        throw std::runtime_error("Missing spin-free parent labels");
    for(size_t i=0;i<photons.lines.size();++i)
        if(power.lines[i].weight!=photons.lines[i].weight*photons.lines[i].energyHartree)
            throw std::runtime_error("Power and photon-rate mismatch");
    job.task=PropertyTask::Energy;
    spec.method=PostHFMethod::CASCI;
    spec.ci.inactive={0};
    spec.ci.active={1,2};
    spec.quantity=CIScanQuantity::ExcitedTotal;
    spec.ci.correction=MRPT2Method::StronglyContractedNEVPT2;
    const auto pt=PresentProperties(CalculateProperties(job),{});
    if(pt.report.find("SC-NEVPT2")==std::string::npos ||
        pt.report.find("uncorrected CI parent")==std::string::npos)
        throw std::runtime_error("Missing corrected CI energy or parent dipole labels");
    ionicReplot(basis);
    radialEmission(basis);
    isotopeRelaxation(basis);
    waterBands(basis);
    std::atomic_bool cancel{true};
    try { CalculateProperties(job,&cancel); }
    catch (const std::runtime_error&) {
        std::cout<<"Property workflow, export and replot passed\n";
        return;
    }
    throw std::runtime_error("Cancelled property job published a result");
}
