#include "PropertyJob.h"
#include "IsotopicField.h"
#include "LinearRovibrational.h"
#include "VibrationalSolverPolicy.h"
#include <algorithm>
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
        profile.absoluteIR=true;
        if(!PresentProperties(data,profile).plot.points.empty())
            throw std::runtime_error("Changing harmonic units changed the IR noise cutoff.");
        profile.irNoiseFloor=0.;
        if(PresentProperties(data,profile).plot.points.empty())
            throw std::runtime_error("The raw IR display override had no effect.");
    }

    void correlatedIR(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        PropertyJob j;
        std::istringstream input("2\nHeH+\nHe 0 0 0\nH 0 0 1.5\n");
        j.surface.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr,1,1);
        j.surface.method=PostHFMethod::MP2;
        j.surface.dipoleMethod=DipoleMethod::FiniteField;
        j.task=PropertyTask::Energy;
        const auto energy=PresentProperties(CalculateProperties(j),{});
        if(energy.report.find("Field evaluations 12")==std::string::npos ||
            energy.report.find("Field sensitivity")==std::string::npos)
            throw std::runtime_error("Missing field-step diagnostics.");

        j.task=PropertyTask::Infrared;
        auto& d=j.derivatives;
        d.gradient=d.hessian=d.dipoleJacobian=DerivativeMethod::Numerical;
        j.preconditionerBasis=basis;
        const auto field=CalculateProperties(j);
        const auto relative=PresentProperties(field,{});
        if(!field.optimization->preconditioned || relative.report.find("Preconditioned BFGS")==std::string::npos)
            throw std::runtime_error("Missing RHF starting Hessian for charged MP2 geometry.");
        PropertyDisplay display;
        display.absoluteIR=true;
        const auto absolute=PresentProperties(field,display);
        j.surface.dipoleMethod=DipoleMethod::RelaxedMP2;
        const auto relaxed=PresentProperties(CalculateProperties(j),display);
        if(field.derivatives->field.evaluations!=156 || field.optimization->point.field.evaluations!=12 ||
            relative.lines.size()!=1 || absolute.lines.size()!=1 || relaxed.lines.size()!=1 ||
            relative.ordinate!="IR intensity (relative)" || absolute.ordinate!="IR intensity (km/mol)" ||
            absolute.report.find("IR intensity (km/mol)")==std::string::npos ||
            relaxed.report.find("Relaxed MP2")==std::string::npos ||
            relative.lines[0].energyHartree!=absolute.lines[0].energyHartree ||
            !(absolute.lines[0].weight>0.) ||
            std::abs(absolute.lines[0].weight/relative.lines[0].weight-IRKmPerMolFactor)>1.e-7 ||
            std::abs(absolute.lines[0].weight/relaxed.lines[0].weight-1.)>1.e-4)
            throw std::runtime_error("MP2 harmonic IR, unit replot or field evaluation count.");

        j.task=PropertyTask::RadialIR;
        j.radiiBohr=Eigen::VectorXd::LinSpaced(51,.5,4.);
        j.levels=2;
        j.maxJ=0;
        const auto radial=CalculateProperties(j);
        j.surface.dipoleMethod=DipoleMethod::FiniteField;
        const auto scan=CalculateProperties(j);
        const auto plot=PresentProperties(scan,display);
        if(scan.curve->approximateDipole || radial.curve->approximateDipole ||
            scan.curve->field.evaluations!=51*12 || plot.ordinate!="Radial IR (km/mol)" ||
            PresentProperties(scan,{}).ordinate!="Radial IR (relative)" ||
            plot.report.find("Finite-field")==std::string::npos ||
            PresentProperties(radial,{}).report.find("Relaxed MP2")==std::string::npos ||
            (scan.curve->permanentDipole-radial.curve->permanentDipole).cwiseAbs().maxCoeff()>2.e-5)
            throw std::runtime_error("Correlated radial dipoles or units.");
    }

    void radialIRReplot(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        // Saved hydrogen fluoride 6-31+G** CCSD energies and RHF dipoles
        // from spectrum_comparison/hf-ccsd-curve.csv. No electronic solves.
        PropertyResult saved;
        auto& job=saved.job;
        job.task=PropertyTask::RadialIR;
        job.levels=2;
        job.maxJ=1;
        job.surface.method=PostHFMethod::CCSD;
        std::istringstream input("2\nHF\nH 0 0 0\nF 0 0 1.76\n");
        job.surface.molecule=saved.geometry=ReadXYZ(input,basis,GeometryUnit::Bohr);
        auto& curve=saved.curve.emplace();
        curve.radiiBohr=Eigen::VectorXd::LinSpaced(31,1.,2.9);
        curve.stateOverlap=Eigen::VectorXd::Ones(31);
        curve.approximateDipole=true;
        const auto m=IsotopeMasses(saved.geometry);
        curve.reducedMass=ElectronMassesPerU*m[0]*m[1]/m.sum();
        curve.lowerHartree.resize(31);
        curve.lowerHartree<<
            -99.652294564559867,-99.798732256576727,-99.911380167608016,-99.997743957270345,
            -100.06354534603973,-100.11318858209016,-100.15009452238898,-100.17694142815961,
            -100.19584022804769,-100.2084634157694,-100.21614073350062,-100.21993096779224,
            -100.22067680989228,-100.21904797373668,-100.21557610916268,-100.21068354016363,
            -100.20470679859817,-100.19791547124153,-100.19052686638418,-100.18271715014141,
            -100.17462969288732,-100.16638133653011,-100.1580671821681,-100.14976434642777,
            -100.14153500067151,-100.13342889489671,-100.12548549226511,-100.11773578884799,
            -100.11020386380879,-100.10290818899888,-100.09586271926366;
        curve.permanentDipole.resize(31);
        curve.permanentDipole<<
            -0.52914928990115895,-0.55071836729923984,-0.57330867418793141,-0.59673399028402085,
            -0.62083088856392299,-0.64546435399251179,-0.67052491939113434,-0.69592511720345696,
            -0.72159750163917069,-0.74749339196970244,-0.77358068407875868,-0.79983988086503621,
            -0.82625889813671116,-0.85282813987371442,-0.87953724013762058,-0.90637400651944611,
            -0.93332518934223963,-0.96037824162831875,-0.98752325562347343,-1.0147545280508123,
            -1.0420714974564318,-1.0694790115362462,-1.0969870078446438,-1.1246097498948477,
            -1.1523647761856595,-1.18027170904901,-1.2083510445821588,-1.23662301240879,
            -1.2651065610573535,-1.2938184963120443,-1.3227727791259793;
        PropertyDisplay d;
        d.temperatureK=373.15;
        const auto small=PresentProperties(saved,d);
        if(!small.radialIR || !small.radialCutoffWarning || small.lines.size()!=3 ||
            small.radialIR->nextJRatio<1. || small.report.find("Warning: population cutoff")==std::string::npos)
            throw std::runtime_error("Truncated HF band passed the population check");
        d.maxJ=13;
        const auto wide=PresentProperties(saved,d);
        // The saved R(0) weight is absorption alone. Include the stimulated
        // emission at its reference line frequency for this temperature.
        constexpr double r0Cm=4008.46721294;
        const double r0Weight=7.18352030632411e-6*
            (1.-std::exp(-r0Cm/(Spectral::wavenumberPerHartree*BoltzmannHartreePerK*d.temperatureK)));
        if(!wide.radialIR || wide.radialIR->nextJRatio>1.e-5 || wide.lines.size()!=27 ||
            wide.report.find("Warning: population cutoff")!=std::string::npos ||
            std::abs(wide.lines[0].energyHartree*Spectral::wavenumberPerHartree-r0Cm)>1.e-6 ||
            std::abs(wide.lines[0].weight/r0Weight-1.)>1.e-7 ||
            std::abs(small.lines[0].weight/wide.lines[0].weight-3.69677449736)>1.e-7)
            throw std::runtime_error("Saved HF radial J replot changed the reference band");
        auto gas=d;
        gas.temperatureK=0.; // the cell temperature must override the main display
        gas.infrared.enabled=true;
        gas.infrared.temperatureK=d.temperatureK;
        gas.infrared.pressureBar=.8;
        gas.infrared.hwhmCmPerAtm=.09;
        gas.infrared.lengthMm=2.;
        gas.infrared.resolutionCm=0.;
        gas.infrared.signal=InfraredSignal::Transmission;
        gas.rangeEV=Spectral::SpectrumRange{r0Cm-.5,r0Cm+.5}.toEV(Spectral::SpectrumUnit::InverseCentimeter);
        const auto cell=PresentProperties(saved,gas);
        if(!cell.radialIR || cell.lines.size()!=wide.lines.size() || cell.ordinate!="Transmission" ||
           cell.plot.points.size()<11 || !(cell.plot.points[5].second>0. && cell.plot.points[5].second<1.) ||
           std::abs(cell.lines[0].weight/(r0Weight*IRKmPerMolFactor)-1.)>1.e-7 ||
           cell.report.find("Gas cell, Transmission")==std::string::npos)
            throw std::runtime_error("Radial gas-cell temperature, absolute strength or transmission");
        // Independent sine-DVR eigvalsh + least squares on the saved CCSD
        // curve. The R(13) line requires the fit to include J=14.
        d.radialModel=RadialModel::Compare;
        const auto compared=PresentProperties(saved,d);
        d.radialModel=RadialModel::Fitted;
        const auto fitted=PresentProperties(saved,d);
        d.radialAlgorithm=Spectral::CISAlgorithm::Davidson;
        const auto sparseFit=PresentProperties(saved,d);
        if(!sparseFit.radialFit || !sparseFit.radialIR || !sparseFit.radialIR->products ||
           sparseFit.radialFit->algorithm!=Spectral::CISAlgorithm::Davidson ||
           sparseFit.report.find("Radial eigensolver Davidson-Liu")==std::string::npos ||
           fitted.report.find("Radial eigensolver Dense")==std::string::npos ||
           sparseFit.lines.size()!=fitted.lines.size())
            throw std::runtime_error("Missing radial Davidson replot or fit diagnostic");
        for(size_t i=0;i<fitted.lines.size();++i)
            if(std::abs(sparseFit.lines[i].energyHartree-fitted.lines[i].energyHartree)>1.e-10 ||
               std::abs(sparseFit.lines[i].weight-fitted.lines[i].weight)>1.e-12)
                throw std::runtime_error("Fitted IR lines changed with radial solver");
        d.radialAlgorithm=Spectral::CISAlgorithm::Automatic;
        if(wide.radialFit || !compared.radialFit || !fitted.radialFit ||
            compared.lines.size()!=wide.lines.size() || fitted.lines.size()!=wide.lines.size() ||
            compared.report.find("DVR line positions")==std::string::npos ||
            fitted.report.find("Fitted line positions")==std::string::npos ||
            fitted.report.find("Maximum line |fit - DVR|")==std::string::npos)
            throw std::runtime_error("Missing radial fit data or comparison report");
        const auto& fit=*compared.radialFit;
        if(fit.maxJ!=14 || fit.levels.size()!=2 ||
            std::abs(fit.levels[1].originCm-3969.52580217)>1.e-6 ||
            std::abs(fit.levels[0].bCm-20.23855265)>1.e-7 ||
            std::abs(fit.levels[1].bCm-19.47222149)>1.e-7 ||
            std::abs(fit.levels[0].dCm-.00197361)>1.e-8 ||
            std::abs(fit.levels[1].dCm-.00191584)>1.e-8)
            throw std::runtime_error("HF effective spectroscopic constants differ from independent fit");
        // Feed the same terms to the harmonic rotor to test the branch
        // assignments independently of the radial line-position evaluator.
        NormalModes fundamental;
        fundamental.rotor=Rotor::Linear;
        fundamental.modes=Eigen::VectorXd::Unit(6,0);
        fundamental.frequenciesCm=Eigen::VectorXd::Constant(1,fit.levels[1].originCm);
        fundamental.dipoleDerivatives=Eigen::Vector3d::UnitX();
        fundamental.intensities=Eigen::VectorXd::Ones(1);
        auto constants=[](const RadialFitLevel& v) {
            return RotorState{Eigen::Vector3d(0.,v.bCm,v.bCm),v.dCm};
        };
        RotorModel model;
        model.lower=constants(fit.levels[0]);
        model.band.upper=constants(fit.levels[1]);
        model.maxLowerJ=fit.maxJ-1;
        const auto band=RotationalBands(fundamental,d.temperatureK,nullptr,1.,1.,IRIntensityUnit::Relative,model);
        if(band.size()!=wide.lines.size()) throw std::runtime_error("Missing fitted HF branches");
        double maximum=0.;
        for(size_t i=0;i<wide.lines.size();++i) {
            const auto& exact=wide.lines[i];
            const auto& line=fitted.lines[i];
            if(std::abs(band[i].wavenumberCm-line.energyHartree*Spectral::wavenumberPerHartree)>1.e-8 ||
                exact.energyHartree!=compared.lines[i].energyHartree ||
                exact.weight!=compared.lines[i].weight || exact.weight!=line.weight)
                throw std::runtime_error("Fitting changed the DVR comparison or integrated weights");
            maximum=(std::max)(maximum,std::abs(line.energyHartree-exact.energyHartree)*Spectral::wavenumberPerHartree);
        }
        std::cout<<"HF fit, maximum line discrepancy through lower J=13 "<<maximum<<" cm^-1\n";
        if(std::abs(maximum-.08355926)>1.e-6)
            throw std::runtime_error("HF fitted lines did not reproduce the reference residual");
        // The fit range follows the requested cutoff, even for cold spectra.
        d.temperatureK=0.;
        d.maxJ=6;
        const auto cold=PresentProperties(saved,d);
        if(cold.lines.size()!=1 || cold.radialFit->maxJ!=7 ||
            std::abs(cold.radialFit->levels[0].bCm-20.24080075)>1.e-7 ||
            std::abs(cold.lines.front().energyHartree*Spectral::wavenumberPerHartree-
                cold.radialFit->transitionCm(0,1,0,1))>1.e-8)
            throw std::runtime_error("Replot failed to refit the requested range at zero temperature");
        d.massesU=m;
        d.massesU[0]*=2.;
        const auto heavy=PresentProperties(saved,d);
        if(!(heavy.radialFit->levels[0].bCm<.6*cold.radialFit->levels[0].bCm))
            throw std::runtime_error("Radial fit reused stale isotope constants");
        d.massesU.resize(0);
        d.radialModel=RadialModel::DVR;
        d.levels=3;
        d.populatedLevels=2;
        d.temperatureK=1800.;
        d.maxJ=2;
        d.evenSpinWeight=0.;
        const auto hot=PresentProperties(saved,d);
        if(hot.lines.size()!=6 || hot.report.find("1,1   2,0")==std::string::npos ||
           hot.report.find("0,0   1,1")!=std::string::npos || job.levels!=2 || job.maxJ!=1)
            throw std::runtime_error("Radial replot ignored hot levels, spin weights or modified the source");
        d.levels=2;
        bool rejected=false;
        try { PresentProperties(saved,d); }
        catch(const std::invalid_argument&) { rejected=true; }
        if(!rejected) throw std::runtime_error("Accepted populated level count equal to the full count");
        d={};
        d.temperatureK=373.15;
        if(PresentProperties(saved,d).report!=small.report)
            throw std::runtime_error("Failed replot mutated the saved potential");
    }

    void waterIR(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        PropertyJob j;
        j.task=PropertyTask::Infrared;
        std::istringstream xyz("3\nH2O\nO 0 0 0\nH 1.4 1.1 0\nH -1.4 1.1 0\n");
        j.surface.molecule=ReadXYZ(xyz,basis,GeometryUnit::Bohr);
        j.derivatives.hessian=j.derivatives.dipoleJacobian=DerivativeMethod::Analytical;
        const auto water=CalculateProperties(j);
        const auto sticks=PresentProperties(water,{});
        PropertyDisplay d;
        d.resolveRotation=true;
        d.evenSpinWeight=0.;
        const auto odd=PresentProperties(water,d);
        if(sticks.lines.size()!=3 || odd.lines.empty() ||
            odd.report.find("C2 exchange about axis b")==std::string::npos ||
            odd.report.find("   R   0,")!=std::string::npos ||
            odd.report.find("   R   1,")==std::string::npos)
            throw std::runtime_error("Water C2 exchange or odd-only lower state missing");
        d.temperatureK=40.;
        d.evenSpinWeight=1.;
        d.oddSpinWeight=3.;
        // Spin weighting alone preserves the areas. Turning on the
        // rotation-dependent dipole can change them.
        d.hermanWallis=false;
        const auto warm=PresentProperties(water,d);
        double sum=0., reference=0.;
        for(const auto& line:warm.lines) sum+=line.weight;
        for(const auto& line:sticks.lines) reference+=line.weight;
        if(!(reference>0.) || !(std::abs(sum/reference-1.)<1.e-9) ||
            warm.report.find("Automatic top resolution")==std::string::npos)
            throw std::runtime_error("Water spin weighting changed the integrated harmonic intensity");
        d.hermanWallis=true;
        const auto hw=PresentProperties(water,d);
        double area=0.;
        for(const auto& l:hw.lines) area+=l.weight;
        if(!hw.generalRotor || hw.report.find("Herman-Wallis on")==std::string::npos ||
           !(area>0. && std::abs(area/sum-1.)>1.e-5))
            throw std::runtime_error("Water centrifugal intensities not applied on replot");
        d.hermanWallis=false;
        d.rotor.maxLowerJ=4;
        d.rotor.bands[0].upper.constantsCm=Eigen::Vector3d(27.,14.,9.);
        d.rotor.bands[0].upper.distortionCm=.0004;
        const auto effective=PresentProperties(water,d);
        if(effective.report.find("Upper mode 1")==std::string::npos ||
            effective.report.find("Maximum lower J 4")==std::string::npos ||
            effective.report.find("Automatic top resolution")!=std::string::npos ||
            effective.report.find("   R   5,")!=std::string::npos ||
            effective.report.find("C2 exchange about axis b")==std::string::npos ||
            effective.lines.empty() || effective.lines.front().energyHartree==warm.lines.front().energyHartree)
            throw std::runtime_error("Effective top parameters or J cutoff ignored on a saved water spectrum");
        d.rotor={};
        if(PresentProperties(water,d).report!=warm.report)
            throw std::runtime_error("Resetting top parameters did not restore the rigid calculation");
        d.massesU=IsotopeMasses(water.geometry);
        d.massesU[1]=2.01410177812;
        try { PresentProperties(water,d); }
        catch(const std::invalid_argument&) { return; }
        throw std::runtime_error("HDO accepted the H2O spin statistics");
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
            // Both surfaces request two levels. Compare Automatic against
            // the opposite solver on the very same saved electronic curves.
            const int interior=int(grid[2])-2;
            const bool iterative=interior>=automaticRadialThreshold(j.levels);
            PropertyDisplay alternate;
            alternate.radialAlgorithm=iterative ? Spectral::CISAlgorithm::Dense : Spectral::CISAlgorithm::Davidson;
            const auto other=PresentProperties(result,alternate);
            const auto expected=iterative ? Spectral::CISAlgorithm::Davidson : Spectral::CISAlgorithm::Dense;
            if(other.lines.size()!=out.lines.size() ||
               out.radialEmissionAlgorithms!=std::array{expected,expected} ||
               other.radialEmissionAlgorithms!=std::array{alternate.radialAlgorithm,alternate.radialAlgorithm} ||
               out.report.find(iterative ? "Radial eigensolver Davidson-Liu" : "Radial eigensolver Dense")==std::string::npos ||
               other.report.find(iterative ? "Radial eigensolver Dense" : "Radial eigensolver Davidson-Liu")==std::string::npos ||
               std::abs(other.lines[0].energyHartree-out.lines[0].energyHartree)>1.e-11 ||
               std::abs(other.lines[0].weight/out.lines[0].weight-1.)>1.e-9)
                throw std::runtime_error("Radial emission changed with the eigensolver");
            PropertyDisplay d;
            d.levels=2;
            d.upperLevels=1;
            auto cold=PresentProperties(result,d);
            if(interior==159) {
                // At this resolution the two surfaces favor different
                // solvers when the lower window is widened to three.
                auto mixed=d;
                mixed.levels=3;
                const auto separate=PresentProperties(result,mixed);
                if(separate.lines.size()!=3 ||
                   separate.radialEmissionAlgorithms!=std::array{Spectral::CISAlgorithm::Dense,Spectral::CISAlgorithm::Davidson} ||
                   separate.report.find("Lower radial eigensolver Dense")==std::string::npos ||
                   separate.report.find("Upper radial eigensolver Davidson-Liu")==std::string::npos ||
                   std::abs(separate.lines[0].energyHartree-out.lines[0].energyHartree)>1.e-11 ||
                   std::abs(separate.lines[0].weight/out.lines[0].weight-1.)>1.e-9)
                    throw std::runtime_error("Independent radial solvers changed the emission origin or report");
            }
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

    void collisionMoments(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        std::istringstream input("2\nhydrogen fluoride\nH 0 0 0\nF 0 0 0.92\n");
        PropertyJob j;
        j.task=PropertyTask::Infrared;
        j.surface.molecule=ReadXYZ(input,basis,GeometryUnit::Angstrom);
        j.derivatives.hessian=j.derivatives.dipoleJacobian=DerivativeMethod::Analytical;
        j.molecularCollisions=true;
        j.moments={CollisionMomentMethod::Composite,0};
        j.partnerBasis=basis;
        j.partnerXYZ="2\nnitrogen\nN 0 0 0\nN 0 0 1.10\n";
        const auto preflight=[&](const std::string& reason) {
            try {
                CalculateProperties(j,nullptr,[](const auto&) {
                    throw std::runtime_error("Invalid collision basis started optimization");
                });
            } catch(const std::invalid_argument& error) {
                if(std::string(error.what()).find(reason)!=std::string::npos) return;
                throw;
            }
            throw std::runtime_error("Invalid collision basis was accepted");
        };
        preflight("correction basis");
        j.momentCorrection.emplace().atoms={*basis.FindAtomByZ(1),*basis.FindAtomByZ(9)};
        preflight("Balance gas");
        j.partnerXYZ="2\nhydrogen\nH 0 0 0\nH 0 0 .74\n";
        j.momentCorrectionName="STO-3G";
        const auto data=CalculateProperties(j);
        if(!data.molecularParameters || !data.partnerParameters ||
           data.molecularParameters->momentMethod!=CollisionMomentMethod::Composite ||
           data.partnerParameters->momentMethod!=CollisionMomentMethod::Composite)
            throw std::runtime_error("Missing absorber or buffer-gas CC correction");
        PropertyDisplay d;
        auto& p=d.infrared;
        p.enabled=p.molecularWidths=true;
        p.partnerXYZ=j.partnerXYZ;
        p.moleFraction=.1;
        p.sampleStepCm=1.;
        p.moments=j.moments;
        const auto output=PresentProperties(data,d);
        if(output.plot.points.empty() || output.report.find("MP2 + [CCSD(T) - MP2]")==std::string::npos ||
           output.report.find("moment correction basis   STO-3G")==std::string::npos)
            throw std::runtime_error("Missing composite moment report or spectrum");
        for(const auto choice:{CollisionMomentSelection{},CollisionMomentSelection{CollisionMomentMethod::RHF},
                               CollisionMomentSelection{CollisionMomentMethod::Composite,1}}) {
            p.moments=choice;
            try { PresentProperties(data,d); }
            catch(const std::invalid_argument&) { continue; }
            throw std::runtime_error("Incompatible collision response reused on replot");
        }
    }

    void co2GridProgress(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        std::istringstream input("3\nCO2\nO 0 0 -1.16\nC 0 0 0\nO 0 0 1.16\n");
        PropertyJob j;
        j.task=PropertyTask::AnharmonicIR;
        j.surface.molecule=ReadXYZ(input,basis,GeometryUnit::Angstrom);
        j.surface.molecule.spherical=true;
        j.surface.method=PostHFMethod::MP2;
        j.co2Grid.emplace();
        j.jobs=1;
        j.molecularCollisions=true;
        const auto serial=CalculateProperties(j);
        if(!serial.molecularParameters || serial.molecularParameters->momentMethod!=CollisionMomentMethod::MP2)
            throw std::runtime_error("Wrong automatic collision moments for uncorrected CO2");
        j.molecularCollisions=false;
        j.jobs=2;
        std::size_t done=0,total=0;
        int steps=0,grids=0;
        auto stage=[&](const std::string& name,std::size_t n,std::size_t size) {
            if(name.empty() || !size || n>size || (n ? (size!=total || n<=done) : done!=total))
                throw std::runtime_error("Invalid CO2 progress sequence");
            done=n;
            total=size;
            if(n==size) {
                if(size==5) ++steps;
                if(size==23) ++grids; // two 14-point grids, five shared geometries
            }
        };
        const auto parallel=CalculateProperties(j,nullptr,{},stage);
        if(!steps || grids!=1 || done!=total || parallel.job.surface.progress ||
           !serial.forceField || !parallel.forceField || !parallel.co2Modes ||
           parallel.mp2RadiusBohr!=serial.mp2RadiusBohr ||
           !parallel.forceField->quarticCm.isApprox(serial.forceField->quarticCm,1.e-10) ||
           !parallel.forceField->dipole3.isApprox(serial.forceField->dipole3,1.e-10))
            throw std::runtime_error("Serial and parallel CO2 grids disagree or missing progress");
        PropertyDisplay d;
        d.resolveRotation=true;
        d.anharmonic.method=AnharmonicMethod::VCI;
        d.rangeEV=Spectral::SpectrumRange{500.,900.}.toEV(Spectral::SpectrumUnit::InverseCentimeter);
        auto& p=d.infrared;
        p.enabled=p.co2Grid=p.co2SelfWidth=true;
        p.sampleStepCm=1.;
        const auto optical=PresentProperties(serial,d);
        p.co2SelfWidth=false;
        p.molecularWidths=p.molecularStateWidths=p.molecularLineMixing=true;
        const auto general=PresentProperties(serial,d);
        if(optical.lines.empty() || general.lines.size()!=optical.lines.size() ||
           general.report.find("CO2 rovibrational lines")==std::string::npos ||
           general.report.find("Auto selected MP2 permanent moments")==std::string::npos ||
           general.report.find("State-dependent molecular HWHM")==std::string::npos)
            throw std::runtime_error("Missing CO2 grid lines or molecular collision rates");
        for(std::size_t i=0;i<optical.lines.size();++i)
            if(optical.lines[i].energyHartree!=general.lines[i].energyHartree ||
               optical.lines[i].weight!=general.lines[i].weight)
                throw std::runtime_error("Changing collisions modified the optical CO2 lines");
        p.naturalCO2=true;
        const auto natural=PresentProperties(serial,d);
        if(natural.lines.size()<=general.lines.size() ||
           natural.report.find("627   same-isotopologue self bath")==std::string::npos)
            throw std::runtime_error("Missing CO2 isotope-specific molecular widths");
        std::atomic_bool stop{false};
        try {
            CalculateProperties(j,&stop,{},[&](const std::string&,std::size_t n,std::size_t){
                if(n) stop=true;
            });
        } catch(const std::runtime_error&) {
            if(stop) return;
            throw;
        }
        throw std::runtime_error("Cancelled CO2 grid returned partial data");
    }

    void co2AnharmonicRotation(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        std::istringstream input("3\nCO2\nO 0 0 -1.16\nC 0 0 0\nO 0 0 1.16\n");
        PropertyResult raw;
        raw.job.task=PropertyTask::AnharmonicIR;
        raw.geometry=raw.job.surface.molecule=ReadXYZ(input,basis,GeometryUnit::Angstrom);
        raw.job.surface.maxIterations=0; // Replot must use the stored tensors.
        auto carbon13=IsotopeMasses(raw.geometry);
        carbon13[1]=13.00335483507;
        const Eigen::Vector3d typedMasses(15.99491462,12.,15.99491462);
        const Eigen::Vector3d rounded(15.995,12.,15.995);
        if(!SupportsCO2Rotation(raw.geometry) || !SupportsCO2Rotation(raw.geometry,carbon13) ||
           !SupportsNaturalCO2(raw.geometry) || !SupportsNaturalCO2(raw.geometry,typedMasses) ||
           SupportsNaturalCO2(raw.geometry,carbon13) || SupportsNaturalCO2(raw.geometry,rounded) ||
           !SupportsCO2Rotation(raw.geometry,rounded))
            throw std::runtime_error("Neutral CO2 rotor eligibility");
        carbon13[2]=17.999;
        auto charged=raw.geometry;
        --charged.alphaElectrons;
        auto bent=raw.geometry;
        bent.atoms[1].position.X=.1;
        if(SupportsCO2Rotation(raw.geometry,carbon13) || SupportsCO2Rotation(charged) || SupportsCO2Rotation(bent))
            throw std::runtime_error("Unsupported CO2 rotor geometry, charge or isotope");

        // Synthetic internal springs in Cartesian coordinates allow a fast
        // end-to-end replot. Include a small numerical bend splitting.
        auto& eq=raw.derivatives.emplace();
        eq.gradient.setZero(9);
        Eigen::MatrixXd q=Eigen::MatrixXd::Zero(4,9);
        for(int i=0;i<3;++i) {
            q(i,i)=q(i,i+6)=1.;
            q(i,i+3)=-2.;
        }
        q(3,2)=-1.;
        q(3,8)=1.;
        eq.hessian=q.transpose()*Eigen::Vector4d(.05,.050001,.5,.6).asDiagonal()*q;
        eq.dipoleJacobian=q.topRows(3);
        const auto m=AnalyzeVibrations(raw.geometry,eq.hessian,eq.dipoleJacobian);
        auto& f=raw.forceField.emplace();
        f.modes={0,1,2,3};
        f.frequenciesCm=m.frequenciesCm;
        f.cubicCm.setZero(4,16);
        f.quarticCm.setZero(16,16);
        // Include symmetry-allowed coupling between the bend overtone
        // and symmetric stretch, plus a small quartic bend potential.
        for(int i=0;i<2;++i) {
            f.cubicCm(i,4*i+2)=f.cubicCm(i,8+i)=f.cubicCm(2,5*i)=40.;
            f.quarticCm(5*i,5*i)=12.;
        }
        f.quarticCm(0,5)=f.quarticCm(5,0)=4.;
        for(int i:{1,4}) for(int j:{1,4}) f.quarticCm(i,j)=4.;
        f.dipole1=m.dipoleDerivatives*(Spectral::wavenumberPerHartree/m.frequenciesCm.array()).sqrt().matrix().asDiagonal();
        f.dipole2.setZero(3,16);
        f.dipole3.setZero(3,64);
        SetVibrationalAngularMomentum(f,m);
        PropertyDisplay d;
        d.resolveRotation=true;
        d.absoluteIR=true;
        d.temperatureK=296.;
        auto reject=[&] {
            try { PresentProperties(raw,d); }
            catch(const std::invalid_argument&) { return; }
            throw std::runtime_error("Incompatible VCI rotation request accepted");
        };
        reject(); // VPT2
        d.anharmonic.method=AnharmonicMethod::VCI;
        d.rotor.band.doublingCm=.002;
        reject();
        d.rotor={};
        const auto resolved=PresentProperties(raw,d);
        if(!resolved.anharmonic || resolved.lines.size()<=1000 || resolved.plot.points.empty() ||
           resolved.report.find("CO2 rovibrational lines")==std::string::npos ||
           resolved.report.find("1000 strongest rotational lines")==std::string::npos ||
           resolved.report.find("   Q   2,0,e")==std::string::npos ||
           resolved.report.find("Hot band")==std::string::npos)
            throw std::runtime_error("Missing CO2 VCI rotation or hot bands");
        const auto start=resolved.report.find("Lower -> upper level   branch");
        const auto end=resolved.report.find("Normal-coordinate derivatives",start);
        if(start==std::string::npos || end==std::string::npos ||
           std::count(resolved.report.begin()+start,resolved.report.begin()+end,'\n')!=1001)
            throw std::runtime_error("VCI rotation report length");
        double before=0.,after=0.;
        for(const auto& l:resolved.anharmonic->lines) before+=l.weight*IRKmPerMolFactor;
        for(const auto& l:resolved.lines) after+=l.weight;
        if(!(before>0. && std::abs(after/before-1.)<1.e-10))
            throw std::runtime_error("VCI rotation changed the net integrated intensity");
        d.coupled.enabled=true;
        d.coupled.maxLowerJ=8;
        const auto coupled=PresentProperties(raw,d);
        if(coupled.lines.empty() || coupled.report.find("rotational Coriolis on")==std::string::npos ||
           coupled.report.find("CO2 rovibrational lines")==std::string::npos)
            throw std::runtime_error("Missing CO2 coupled VCI replot");
        d.coupled={};
        d.resolveRotation=false;
        const auto vibration=PresentProperties(raw,d);
        if(!vibration.anharmonic || vibration.lines.size()!=vibration.anharmonic->lines.size() ||
           vibration.report.find("CO2 rovibrational lines")!=std::string::npos || f.frequenciesCm!=m.frequenciesCm)
            throw std::runtime_error("Rotation replot modified the original field");

        d.infrared=CO2CellPreset();
        reject(); // natural mixture requires resolved VCI
        d.resolveRotation=true;
        d.infrared.moleFraction=.1;
        reject(); // the capture model is for self broadening
        d.infrared.moleFraction=1.;
        d.infrared.resolutionCm=0.;
        d.infrared.sampleStepCm=.1;
        const auto strongest=std::max_element(resolved.lines.begin(),resolved.lines.end(),
            [](const auto& a,const auto& b){ return a.weight<b.weight; });
        const double center=strongest->energyHartree*Spectral::wavenumberPerHartree;
        d.rangeEV=Spectral::SpectrumRange{center-1.,center+1.}.toEV(Spectral::SpectrumUnit::InverseCentimeter);
        bool isotopesDone=false;
        const auto mixed=PresentProperties(raw,d,nullptr,[&](const std::string&,std::size_t n,std::size_t total){
            if(n==4 && total==4) isotopesDone=true;
        });
        if(mixed.ordinate!="Absorbed fraction" || mixed.plot.points.size()<21 ||
           !isotopesDone ||
           mixed.report.find("Natural CO2")==std::string::npos ||
           mixed.report.find("627   ")==std::string::npos ||
           mixed.report.find("Beer-Lambert")==std::string::npos)
            throw std::runtime_error("Missing CO2 gas-cell mixture or detector spectrum");

        // Locate neighboring 636 R lines with exchange selection switched
        // off. The ground state permits only even J for two spin-zero 16O
        // nuclei. Checking band area alone misses a redistribution to odd J.
        const auto x=CoordinatesBohr(raw.geometry);
        const auto primary=SymmetrizeLinearTriatomic(x,m,f);
        carbon13[2]=carbon13[0];
        const auto model=ReweightLinearTriatomic(x,primary.modes,primary.field,carbon13);
        const auto warm=AnharmonicInfrared(model.field,d.anharmonic,d.infrared.temperatureK);
        const auto probes=LinearRovibrationalBands(model.modes,model.field,warm,d.infrared.temperatureK,false,11);
        raw.job.massesU=typedMasses;
        const auto typed=PresentProperties(raw,d);
        raw.job.massesU.resize(0);
        for(int j:{10,11}) {
            const LinearRovibrationalLine* probe=nullptr;
            for(const auto& l:probes)
                if(l.lower==0 && l.upperL==0 && l.lowerJ==j && l.upperJ==j+1 && (!probe || l.weight>probe->weight))
                    probe=&l;
            if(!probe) throw std::runtime_error("Missing 636 R-branch probe");
            auto area=[&](const PropertyOutput& spectrum) {
                double sum=0.;
                for(const auto& l:spectrum.lines)
                    if(std::abs(l.energyHartree*Spectral::wavenumberPerHartree-probe->wavenumberCm)<1.e-5)
                        sum+=l.weight;
                return sum;
            };
            const double reference=area(mixed),entered=area(typed);
            if(j%2 ? (reference!=0. || entered!=0.) : !(reference>0. && std::abs(entered/reference-1.)<1.e-6))
                throw std::runtime_error("Typed 16O masses changed 636 exchange symmetry or line strength");
        }
        d.infrared.naturalCO2=false;
        d.infrared.signal=InfraredSignal::Transmission;
        d.infrared.lengthMm=.001;
        const auto thin=PresentProperties(raw,d);
        d.infrared.lengthMm*=2.;
        const auto thicker=PresentProperties(raw,d);
        if(thin.ordinate!="Transmission" || thin.plot.points.size()!=thicker.plot.points.size() ||
           !(thin.plot.points[10].second>0. && thin.plot.points[10].second<1.))
            throw std::runtime_error("Missing absolute gas-cell transmission");
        for(std::size_t i=0;i<thin.plot.points.size();++i) {
            const double t=thin.plot.points[i].second;
            if(!(std::abs(t*t-thicker.plot.points[i].second)<1.e-12))
                throw std::runtime_error("Doubling gas path must square monochromatic transmission");
        }
        if(!(CO2SelfWidth(296.75)>CO2SelfWidth(400.)))
            throw std::runtime_error("CO2 collision temperature dependence");
        const auto water=WaterCellPreset();
        ValidateInfraredOptions(water);
        if(!water.waterSelfWidth || water.co2SelfWidth || water.hwhmCmPerAtm!=WaterSelfWidth(294.2) ||
           std::abs(water.hwhmCmPerAtm-.0780713)>1.e-6 ||
           std::abs(WaterSelfWidth(400.)/WaterSelfWidth(300.)-std::pow(.75,7./6.))>1.e-12)
            throw std::runtime_error("Water self-capture width or temperature dependence");
        d.infrared.co2InNitrogen=true;
        reject(); // requires both a mixture and J-dependent widths
        d.infrared.moleFraction=.01;
        reject();
        d.infrared.co2StateWidths=true;
        d.infrared.co2LineMixing=true;
        d.infrared.lengthMm=4970.;
        auto hot=d.infrared;
        hot.temperatureK=5000.;
        ValidateInfraredOptions(hot);
        hot.temperatureK=5001.;
        bool rejected=false;
        try { ValidateInfraredOptions(hot); }
        catch(const std::invalid_argument&) { rejected=true; }
        if(!rejected) throw std::runtime_error("J-dependent CO2 temperature accepted above 5000 K");
        const auto diluted=PresentProperties(raw,d);
        if(diluted.report.find("N2 balance gas")==std::string::npos ||
           diluted.plot.points.size()!=thin.plot.points.size())
            throw std::runtime_error("Missing CO2-N2 gas mixture");
        d.infrared.moleFraction=1.;
        reject();
        auto wrong=raw.job;
        wrong.surface.method=PostHFMethod::MP2;
        wrong.co2Grid.emplace();
        wrong.surface.molecule=bent;
        try { CalculateProperties(wrong); }
        catch(const std::invalid_argument&) { return; }
        throw std::runtime_error("Accepted a bent symmetric CO2 grid");
    }

    void waterAnharmonic(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        std::istringstream input("3\nH2O\nO 0 0 0\nH 1.4 1.1 0\nH -1.4 1.1 0\n");
        PropertyJob j;
        j.task=PropertyTask::AnharmonicIR;
        j.surface.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr);
        j.derivatives.hessian=j.derivatives.dipoleJacobian=DerivativeMethod::Analytical;
        auto raw=CalculateProperties(j);
        if(!raw.forceField || raw.forceField->evaluations!=18 || !raw.optimization->converged)
            throw std::runtime_error("Missing optimized water force field");
        raw.job.surface.maxIterations=0; // Every subsequent spectrum must use the saved field.
        PropertyDisplay d;
        auto reject=[&] {
            try { PresentProperties(raw,d); }
            catch(const std::invalid_argument&) { return; }
            catch(const std::length_error&) { return; }
            throw std::runtime_error("Invalid anharmonic replot succeeded");
        };
        d.anharmonic.basisQuanta=16;
        reject();
        d.anharmonic.basisQuanta=4;
        d.resolveRotation=true;
        reject();
        d.resolveRotation=false;
        d.massesU=IsotopeMasses(raw.geometry);
        d.massesU[1]*=2.;
        reject();
        d.massesU=IsotopeMasses(raw.geometry);
        const auto cold=PresentProperties(raw,d);
        if(!cold.anharmonic || cold.anharmonic->levels.size()!=35 || cold.lines.size()<6 ||
           cold.plot.points.empty() || cold.report.find("Hot band")!=std::string::npos)
            throw std::runtime_error("Missing cold water anharmonic spectrum");
        for(const auto* label:{"Harmonic reference","Anharmonic IR","VPT2","Fundamental","Overtone",
                               "Combination","Active-mode ZPE","Normal-coordinate derivatives","1,2,3,3"})
            if(cold.report.find(label)==std::string::npos)
                throw std::runtime_error(std::string("Anharmonic report missing ")+label);
        const auto& levels=cold.anharmonic->levels;
        const double bend=levels[1].energyCm-levels[0].energyCm;
        const double harmonic=raw.forceField->frequenciesCm[0];
        if(!(bend>.8*harmonic && bend<harmonic-1.))
            throw std::runtime_error("Water bend should shift below the harmonic frequency");
        d.absoluteIR=true;
        const auto absolute=PresentProperties(raw,d);
        if(absolute.ordinate!="IR intensity (km/mol)" || absolute.lines.size()!=cold.lines.size())
            throw std::runtime_error("Anharmonic intensity unit label or line count");
        for(size_t i=0;i<cold.lines.size();++i)
            if(absolute.lines[i].energyHartree!=cold.lines[i].energyHartree ||
               absolute.lines[i].weight!=cold.lines[i].weight*IRKmPerMolFactor)
                throw std::runtime_error("Anharmonic integrated intensity conversion");
        d.irNoiseFloor=1.;
        if(!PresentProperties(raw,d).plot.points.empty())
            throw std::runtime_error("Anharmonic noise floor in relative units");
        d.irNoiseFloor=0.;
        d.temperatureK=900.;
        d.anharmonic.method=AnharmonicMethod::VCI;
        d.resolveRotation=true;
        const auto waterRotation=PresentProperties(raw,d);
        if(waterRotation.report.find("H2O rovibrational lines")==std::string::npos ||
           waterRotation.lines.size()<=waterRotation.anharmonic->lines.size())
            throw std::runtime_error("Water VCI asymmetric-top structure missing");
        d.coupled.enabled=true;
        d.coupled.maxLowerJ=3;
        const auto top=PresentProperties(raw,d);
        if(top.lines.empty() || top.report.find("rotational Coriolis on")==std::string::npos ||
           top.report.find("H2O rovibrational lines")==std::string::npos)
            throw std::runtime_error("Missing general coupled top replot");
        d.coupled={};
        d.resolveRotation=false;
        d.anharmonic.maxQuanta=3;
        d.anharmonic.populatedQuanta=2;
        d.profile=Spectral::ElectronicSpectrum::LineShape::Gaussian;
        const auto warm=PresentProperties(raw,d);
        if(warm.report.find("VCI")==std::string::npos || warm.report.find("Hot band")==std::string::npos ||
           warm.lines.size()<=cold.lines.size() || warm.plot.points.empty() ||
           warm.anharmonic->levels[0].population>=1. || warm.anharmonic->levels[0].energyCm==levels[0].energyCm)
            throw std::runtime_error("Thermal VCI replot of the saved anharmonic field");
        d.anharmonic.maxStates=8;
        const auto automatic=PresentProperties(raw,d);
        if(!automatic.anharmonic || automatic.anharmonic->algorithm!=Spectral::CISAlgorithm::Dense ||
           automatic.anharmonic->levels.size()!=8 || automatic.anharmonic->products ||
           automatic.report.find("VCI eigensolver Dense")==std::string::npos ||
           automatic.report.find("levels returned 8 of 35")==std::string::npos)
            throw std::runtime_error("Automatic partial VCI replot lost the dense solver or level limit");
        d.anharmonic.algorithm=Spectral::CISAlgorithm::Davidson;
        const auto partial=PresentProperties(raw,d);
        if(warm.report.find("VCI eigensolver Dense")==std::string::npos ||
           warm.report.find("Partial VCI")!=std::string::npos ||
           !partial.anharmonic || partial.anharmonic->levels.size()!=8 || partial.plot.points.empty() ||
           partial.report.find("VCI eigensolver Davidson-Liu")==std::string::npos ||
           partial.report.find("Partial VCI spectrum")==std::string::npos ||
           partial.report.find("levels returned 8 of 35")==std::string::npos ||
           partial.report.find("upper estimate")==std::string::npos ||
           partial.report.find("Hot band")==std::string::npos)
            throw std::runtime_error("Partial VCI report lost truncation, thermal or solver information");
        for(int i=0;i<8;++i)
            if(std::abs(partial.anharmonic->levels[i].energyCm-warm.anharmonic->levels[i].energyCm)>1.e-6)
                throw std::runtime_error("Water VCI levels changed when switching solver on replot");
        std::cout<<"Water harmonic / VPT2 / VCI bend (cm^-1) "<<harmonic<<"  "<<bend<<"  "
                 <<warm.anharmonic->levels[1].energyCm-warm.anharmonic->levels[0].energyCm<<'\n';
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

    void weakFirstOvertone(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        // A nearly symmetric oscillator with an odd dipole has a weak 0->2
        // line and a bright 0->3 line. A one-level probe misses the latter.
        PropertyResult saved;
        auto& job=saved.job;
        job.task=PropertyTask::RadialIR;
        job.levels=2;
        job.maxJ=0;
        job.massesU=Eigen::Vector2d::Constant(2000./ElectronMassesPerU);
        std::istringstream input("2\nModel\nH 0 0 0\nF 0 0 4\n");
        job.surface.molecule=saved.geometry=ReadXYZ(input,basis,GeometryUnit::Bohr);
        auto& c=saved.curve.emplace();
        c.reducedMass=1000.;
        c.radiiBohr=Eigen::VectorXd::LinSpaced(61,1.,7.);
        const auto x=c.radiiBohr.array()-4.;
        c.lowerHartree=.05*x.square();
        c.permanentDipole=x+x.cube();
        c.stateOverlap=Eigen::VectorXd::Ones(x.size());
        const auto small=PresentProperties(saved,{});
        PropertyDisplay d;
        d.levels=4;
        const auto larger=PresentProperties(saved,d);
        const auto& check=*small.radialIR;
        if(small.lines.size()!=1 || larger.lines.size()!=3 || !small.radialCutoffWarning ||
           !check.secondLevelWeight || !check.levelCheckComplete ||
           check.nextLevelWeight>=.001*check.includedWeight || *check.secondLevelWeight<=.01*check.includedWeight ||
           std::abs(larger.lines[2].weight-*check.secondLevelWeight)>1.e-14 ||
           small.report.find("Warning: next two final levels")==std::string::npos)
            throw std::runtime_error("A weak first overtone hid a bright omitted radial band");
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
        if(a.report.find("electronic term unverified")==std::string::npos ||
           a.report.find("Spin-free Sigma")==std::string::npos)
            throw std::runtime_error("Missing open-shell radial model warning");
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
    correlatedIR(basis);
    radialIRReplot(basis);
    waterIR(basis);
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
    display.hermanWallis=false;
    const auto fixedDipole=PresentProperties(ir,display);
    if(!rotational.generalRotor || fixedDipole.lines.size()!=rotational.lines.size() || rotational.lines.empty() ||
       fixedDipole.lines[0].energyHartree!=rotational.lines[0].energyHartree ||
       std::abs(fixedDipole.lines[0].weight/rotational.lines[0].weight-1.)<1.e-5)
        throw std::runtime_error("Missing or displaced Herman-Wallis line in isotope replot");
    display.hermanWallis=true;
    if(rotational.plot.points.size()<4 || rotational.report.find("   R   0,")==std::string::npos ||
        rotational.report.find("   P   1,")==std::string::npos)
        throw std::runtime_error("Missing rotational structure");
    display.absoluteIR=true;
    const auto absolute=PresentProperties(ir,display);
    if(absolute.lines.size()!=rotational.lines.size() || absolute.ordinate!="IR intensity (km/mol)")
        throw std::runtime_error("Missing rotational structure in km/mol.");
    for(size_t i=0;i<absolute.lines.size();++i)
        if(absolute.lines[i].energyHartree!=rotational.lines[i].energyHartree ||
            std::abs(absolute.lines[i].weight-rotational.lines[i].weight*IRKmPerMolFactor)>1.e-10)
            throw std::runtime_error("Rotational replot changed a frequency or mis-scaled a line.");
    display.absoluteIR=false;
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
    auto limited=job;
    limited.parents=1;
    limited.soc.cisAlgorithm=Spectral::CISAlgorithm::Davidson;
    const auto selected=PresentProperties(CalculateProperties(limited),display);
    if(absorption.report.find("CIS singlet eigensolver Dense")==std::string::npos ||
       absorption.report.find("CIS triplet eigensolver Dense")==std::string::npos ||
       selected.report.find("CIS singlet eigensolver Davidson-Liu")==std::string::npos ||
       selected.report.find("CIS triplet eigensolver Davidson-Liu")==std::string::npos)
        throw std::runtime_error("Incorrect spin-orbit parent solver report");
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
    weakFirstOvertone(basis);
    ionicReplot(basis);
    radialEmission(basis);
    isotopeRelaxation(basis);
    collisionMoments(basis);
    co2GridProgress(basis);
    co2AnharmonicRotation(basis);
    waterAnharmonic(basis);
    waterBands(basis);
    std::atomic_bool cancel{true};
    try { CalculateProperties(job,&cancel); }
    catch (const std::runtime_error&) {
        std::cout<<"Property workflow, export and replot passed\n";
        return;
    }
    throw std::runtime_error("Cancelled property job published a result");
}
