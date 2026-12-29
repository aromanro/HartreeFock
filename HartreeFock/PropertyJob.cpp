#include "PropertyJob.h"
#include "SCFCancellation.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include "ChemUtils.h"
#include <algorithm>
#include <iomanip>
#include <limits>
#include <sstream>
#include <numeric>

namespace HartreeFock {
namespace {
    using Stop=const std::atomic_bool*;
    void solverReport(std::ostream& text,Spectral::CISAlgorithm algorithm,const char* label="CIS",
                      int products=0,int restarts=0) {
        if(algorithm!=Spectral::CISAlgorithm::Automatic)
        {
            text<<label<<" eigensolver "<<(algorithm==Spectral::CISAlgorithm::Dense ? "Dense" : "Davidson-Liu");
            if(products) text<<"   products "<<products<<"   restarts "<<restarts;
            text<<'\n';
        }
    }
    void check(Stop stop) {
        if (stop && *stop) throw std::runtime_error("Calculation cancelled");
    }
    SpinOrbitResult spinOrbit(const PropertyJob& job,Systems::Molecule& m,Stop stop) {
        const auto& s=job.surface;
        if (job.parents<0 || s.maxIterations<1 || s.maxDIISiterations<0 || s.normalIterAfterDIIS<0 ||
            !(s.mixing>0. && s.mixing<=1.) || !std::isfinite(s.initialGuess) || !std::isfinite(s.asymmetry))
            throw std::invalid_argument("Invalid SOC reference settings or parent count.");
        if(!s.method || (!IsCI(*s.method) && s.method!=PostHFMethod::CIS) || s.scalarCorrection ||
            CorrectCAS(*s.method,s.ci))
            throw std::invalid_argument("Choose uncorrected CIS, FCI, CASCI or CASSCF for spin-orbit interaction.");
        std::unique_ptr<HartreeFockAlgorithm> solver;
        if(s.restricted) solver=std::make_unique<RestrictedHartreeFock>(s.maxIterations);
        else {
            auto uhf=std::make_unique<UnrestrictedHartreeFock>(s.maxIterations);
            uhf->addAsymmetry=s.addAsymmetry;
            uhf->asymmetry=s.asymmetry;
            solver=std::move(uhf);
        }
        auto& hf=*solver;
        SCFCancellation bridge(stop,hf);
        hf.normalIterAfterDIIS=s.normalIterAfterDIIS;
        hf.maxDIISiterations=s.maxDIISiterations;
        hf.UseDIIS=s.useDIIS;
        hf.useOrthonormalBasis=s.useOrthonormalBasis;
        hf.integralsRepository.SetUseLotsOfMemory(s.useLotsOfMemory);
        hf.alpha=s.mixing;
        hf.initGuess=s.initialGuess;
        hf.enforceAtomicSymmetry=job.enforceAtomicSymmetry;
        hf.Init(&m);
        const auto energy=hf.CalculateStable();
        check(stop);
        if (hf.terminate || !hf.converged || !std::isfinite(energy))
            throw std::runtime_error("SOC reference failed to converge.");
        if (*s.method==PostHFMethod::CIS) {
            if(!s.restricted) throw std::invalid_argument("CIS coupling requires RHF. Use CASCI or FCI for open shells.");
            auto options=job.soc;
            options.cisRootsPerSpin=job.parents;
            return CalculateCISSpinOrbit(static_cast<RestrictedHartreeFock&>(hf),options);
        }
        return CalculateSpinOrbit(hf,*s.method,s.ci,job.parents,job.soc);
    }

    void comparison(std::ostream& out,const char* label,const std::optional<DerivativeComparison>& report) {
        if(!report) return;
        const auto& r=*report;
        out<<label<<"   max |error| "<<r.maximum<<" at row "<<r.row+1<<", column "<<r.column+1
            <<"   RMS "<<r.rms<<"\nRaw analytical\n"<<r.analytical<<"\nNumerical\n"<<r.numerical
            <<"\nAnalytical minus numerical\n"<<r.difference<<'\n';
        if(r.fine.size()) out<<"Full step\n"<<r.coarse<<"\nHalf step\n"<<r.fine<<'\n';
    }
    void sensitivity(std::ostream& out,const char* label,const std::optional<StepSensitivity>& change) {
        if(change) out<<label<<"   step sensitivity |D(h/2) - D(h)|   max "<<change->maximum
                      <<"   RMS "<<change->rms<<'\n';
    }

    void fieldReport(std::ostream& text,const SurfaceSpec& s,const FieldDiagnostics& field) {
        if(!field.evaluations) return;
        text<<"Finite-field steps "<<s.fieldStep<<" and "<<s.fieldStep/2.<<" au, Richardson extrapolated"
            <<"\nField evaluations "<<field.evaluations<<"   minimum occupied overlap "<<field.minimumOverlap
            <<"   max SCF residual "<<field.maxResidual
            <<"\nField sensitivity max |mu(F/2) - mu(F)| "<<field.maximumChange<<" au\n";
        if(field.maximumChange>1.e-5)
            text<<"Warning: dipoles change by more than 1e-5 au. Check convergence with another field step.\n";
    }

    void tensorReport(std::ostream& text,const AnharmonicField& f) {
        const int n=int(f.modes.size());
        text<<"Normal-coordinate derivatives before Taylor factorials, unique symmetric entries\n"
            <<"Modes   cubic or quartic (cm^-1)   dipole xyz through third order (au)\n";
        for(int i=0;i<n;++i) {
            const int a=f.modes[i]+1;
            text<<a<<"   -   "<<f.dipole1.col(i).transpose()<<'\n';
            for(int j=i;j<n;++j) {
                const int b=f.modes[j]+1;
                text<<a<<','<<b<<"   -   "<<f.dipole2.col(i*n+j).transpose()<<'\n';
                for(int k=j;k<n;++k) {
                    const int c=f.modes[k]+1;
                    text<<a<<','<<b<<','<<c<<"   "<<f.cubicCm(i,j*n+k)<<"   "
                        <<f.dipole3.col((i*n+j)*n+k).transpose()<<'\n';
                    for(int l=k;l<n;++l)
                        text<<a<<','<<b<<','<<c<<','<<f.modes[l]+1<<"   "<<f.quarticCm(i*n+j,k*n+l)<<'\n';
                }
            }
        }
    }

    bool anharmonicReport(PropertyOutput& out,std::ostream& text,const PropertyResult& result,
                          const PropertyDisplay& d,Stop cancel) {
        const auto& job=result.job;
        const auto& f=*result.forceField;
        const auto& o=d.anharmonic;
        const bool vpt=o.method==AnharmonicMethod::VPT2;
        out.anharmonic=AnharmonicInfrared(f,o,d.temperatureK,cancel);
        const auto& s=*out.anharmonic;
        out.ordinate=d.absoluteIR ? "IR intensity (km/mol)" : "IR intensity (relative)";
        text<<"\nAnharmonic IR, "<<(vpt ? "VPT2 with resonance mixing" : "VCI")
            <<", J=0, local quartic potential and cubic dipole\nActive harmonic modes";
        for(int k:f.modes) text<<"  "<<k+1;
        text<<"\nDimensionless step "<<job.forceField.step
            <<(f.numerical ? ", energy and dipole differences" : ", Hessian and dipole Jacobian differences")
            <<"\nForce field evaluations "<<f.evaluations<<"   minimum overlap "<<f.minOverlap
            <<"   max SCF residual "<<f.maxResidual<<'\n';
        fieldReport(text,job.surface,f.field);
        if(job.forceField.extrapolate)
            text<<"Richardson extrapolated. Max changes from h to h/2 for cubic and quartic (cm^-1) "
                <<f.cubicChangeCm<<"  "<<f.quarticChangeCm<<", quadratic and cubic dipole (au) "
                <<f.dipole2Change<<"  "<<f.dipole3Change<<'\n';
        const bool partial=int(s.levels.size())<s.basis.rows();
        if(!vpt) {
            text<<"VCI eigensolver "<<(s.algorithm==Spectral::CISAlgorithm::Dense ? "Dense" : "Davidson-Liu")
                <<"   levels returned "<<s.levels.size()<<" of "<<s.basis.rows();
            if(s.products) text<<"   products "<<s.products<<"   restarts "<<s.restarts;
            text<<'\n';
            if(o.maxStates && int(s.levels.size())>o.maxStates)
                text<<"Included all degenerate levels at the cutoff.\n";
            if(partial)
                text<<"Partial VCI spectrum. Transitions involving higher levels are omitted even within the quanta cuts.\n"
                    <<"First excluded level above ground (cm^-1) "<<s.firstExcludedCm<<'\n';
        }
        text<<"Basis "<<s.basis.rows()<<" states   total quanta cuts (basis, final, populated) "
            <<o.basisQuanta<<", "<<o.maxQuanta<<", "<<o.populatedQuanta
            <<"\nActive-mode ZPE (cm^-1) "<<s.levels.front().energyCm
            <<"\nTemperature (K) "<<d.temperatureK<<"   omitted population within basis "
            <<(partial ? "(upper estimate) " : "")<<s.omittedPopulation<<'\n';
        if(s.omittedPopulation>1.e-3)
            text<<"Warning: increase the populated cutoff"<<(partial ? " or level limit" : "")
                <<" and check thermal convergence.\n";
        if(vpt) {
            text<<"Resonance window (cm^-1) "<<o.resonanceCm<<"   coupled pairs "<<s.resonantPairs
                <<"   max perturbative mixing ratio "<<s.maxMixingRatio<<'\n';
            if(s.boundaryResonances) text<<"Warning: "<<s.boundaryResonances
                <<" resonant couplings outside the basis. Increase the basis cutoff.\n";
            if(s.maxMixingRatio>.3) text<<"Warning: strong perturbative mixing. Check the resonance window or compare with VCI.\n";
        } else {
            text<<"Maximum final-state weight in last basis shell "<<s.maxBoundaryWeight<<'\n';
            if(s.maxBoundaryWeight>.01) text<<"Warning: check VCI convergence with a larger basis.\n";
        }
        text<<"Level   cm^-1 above ground   population   dominant quanta in active order   weight   other components >= 1%\n";
        for(int i=0;i<int(s.levels.size());++i) {
            check(cancel);
            const auto& l=s.levels[i];
            text<<i<<"   "<<l.energyCm-s.levels.front().energyCm<<"   "<<l.population<<"   (";
            for(int q:l.quanta) text<<' '<<q;
            text<<" ) "<<l.character;
            for(int j=0;j<s.basis.rows();++j) {
                const double w=s.coefficients(j,i)*s.coefficients(j,i);
                if(w<.01 || std::equal(l.quanta.begin(),l.quanta.end(),s.basis.row(j).begin())) continue;
                text<<"   ( "<<s.basis.row(j)<<" ) "<<w;
            }
            text<<'\n';
        }
        text<<"Band   lower -> upper level   cm^-1   "<<out.ordinate<<"   transition dipole xyz (au)\n";
        bool dark=true;
        for(const auto& t:s.lines) {
            check(cancel);
            const auto& q=s.levels[t.upper].quanta;
            const char* label=t.lower ? "Hot band" :
                std::accumulate(q.begin(),q.end(),0)==1 ? "Fundamental" :
                std::count_if(q.begin(),q.end(),[](int v){return v!=0;})>1 ? "Combination" : "Overtone";
            const double strength=t.weight*(d.absoluteIR ? IRKmPerMolFactor : 1.);
            if(t.weight>d.irNoiseFloor) dark=false;
            out.lines.push_back({t.wavenumberCm/Spectral::wavenumberPerHartree,strength});
            text<<label<<"   "<<t.lower<<" -> "<<t.upper<<"   "<<t.wavenumberCm<<"   "<<strength
                <<"   "<<t.dipole.transpose()<<'\n';
        }
        if(s.lines.empty()) text<<"No active anharmonic transitions at these cutoffs.\n";
        tensorReport(text,f);
        return dark;
    }

    void rotorReport(std::ostream& text,const SurfaceSpec& s,const PropertyDisplay& display,
                     const NormalModes* modes=nullptr) {
        const bool linear=!modes || modes->rotor==Rotor::Linear;
        const auto& r=display.rotor;
        const bool custom=modes && r.custom();
        text<<(!modes ? "Radial rotor with centrifugal potential" :
            custom ? "Effective rotor" : "Rigid rotor, equal upper and lower constants")
            <<", T = "<<display.temperatureK<<" K\n";
        if(custom) {
            const auto lower=r.lower.constantsCm.value_or(modes->rotationalCm);
            auto state=[&](const RotorState& x) {
                const auto abc=x.constantsCm.value_or(lower);
                if(linear) text<<" B "<<abc[1];
                else text<<" A,B,C "<<abc.transpose();
                text<<"   D "<<x.distortionCm;
            };
            const auto band=[&](const RotorBand& b) {
                state(b.upper);
                if(linear) text<<"   q "<<b.doublingCm;
                else text<<"   zeta "<<b.zeta;
                text<<'\n';
            };
            text<<"Rotational constants and isotropic D in cm^-1\nLower";
            state(r.lower);
            text<<"\nDefault upper";
            band(r.band);
            for(const auto& [index,b]:r.bands) {
                text<<"Upper mode "<<index+1;
                band(b);
            }
            if(r.maxLowerJ) text<<"Maximum lower J "<<*r.maxLowerJ
                <<". Populations normalized over this range. Check convergence with a larger cutoff.\n";
            else text<<"Automatic thermal J cutoff.\n";
            if(linear) text<<"Perpendicular bends use f - e = q J(J+1), q in cm^-1. P/R reach e and Q reaches f.\n";
            else text<<"Upper and lower principal axes coincide.\n";
        }
        if(linear) {
            text<<"Spin-free Sigma model. Assumes zero electronic orbital angular momentum along the axis.\n"
                <<"Nuclear spin weights (even J, odd J) ";
        } else {
            if(!r.maxLowerJ && display.temperatureK>0.)
                text<<"Automatic top resolution omits fundamentals totaling at most 1e-18 of the strongest band "
                    <<"and components totaling less than 4e-12 of each retained band. "
                    <<"Set a maximum lower J for a full listing through that J.\n";
            if(r.usesCoriolis(modes->frequenciesCm.size())) text<<"Spin-free symmetric top with first-order axial Coriolis coupling. "
                <<"Perpendicular components use l = K' - K and dimensionless zeta.\n";
            else text<<"Spin-free top model for nondegenerate vibrations. No Coriolis coupling.\n";
            if(modes->exchangeAxis>=0)
                text<<"C2 exchange about axis "<<"abc"[modes->exchangeAxis]
                    <<". Nuclear spin weights (symmetric, antisymmetric) ";
            else
                text<<"No unique supported C2 exchange. Equal nuclear spin weights ";
        }
        text<<display.evenSpinWeight<<", "<<display.oddSpinWeight
            <<". Magnetic degeneracy 2J+1 included once.\n";
        if(!s.restricted || s.molecule.alphaElectrons!=s.molecule.betaElectrons ||
           (s.method && IsCI(*s.method) && s.ci.twiceSpin!=0))
            text<<"Warning: electronic term unverified. Check the spin-free model before interpreting open-shell bands.\n";
        text<<"Electronic fine structure and spin splittings are omitted.\n";
    }

    void radialFitReport(std::ostream& text,const RadialFit& fit,bool fitted) {
        text<<"DVR effective constants, J = 0 through "<<fit.maxJ
            <<"\nG(v) - G(0) + B_v X - D_v X^2, X = J(J+1). All terms in cm^-1.\n"
            <<"v   G(v) - G(0)   B_v   D_v   RMS error   max |error|\n";
        for(size_t v=0;v<fit.levels.size();++v) {
            const auto& level=fit.levels[v];
            text<<v<<"   "<<level.originCm<<"   "<<level.bCm<<"   "<<level.dCm<<"   "
                <<level.rmsCm<<"   "<<level.maxErrorCm<<'\n';
        }
        if(fit.maxJ==2) text<<"Two nonzero J values fix both constants. Increase the range to test the fit.\n";
        text<<(fitted ? "Fitted line positions" : "DVR line positions")
            <<". Populations, strengths and integrated weights use DVR results.\n";
    }

    bool radialConvergence(std::ostream& text,const RadialDiagnostics& d) {
        constexpr double tolerance=.001;
        text<<"Local cutoff checks before plot filters. Populations normalized over the included lower states.\n"
            <<"Increase in partition sum   next two J shells "<<100.*d.nextJRatio<<"%   next lower v "
            <<100.*d.nextVRatio<<"%\nIntegrated IR weight "<<d.includedWeight<<'\n';
        if(d.levelCheckComplete)
            text<<"Additional weight from next final v "<<d.nextLevelWeight<<'\n';
        if(d.secondLevelWeight)
            text<<"Additional weight from second omitted final v "<<*d.secondLevelWeight<<'\n';
        else if(d.levelCheckComplete)
            text<<"Second omitted final v outside the resolved grid. Checked one extra level.\n";
        if(!d.jCheckComplete)
            text<<"Warning: incomplete J check. The grid could not resolve both additional shells.\n";
        if(!d.levelCheckComplete)
            text<<"Warning: next final level could not be verified. Check grid extent and resolution.\n";
        const bool population=d.nextJRatio+d.nextVRatio>tolerance;
        const bool finalState=d.levelCheckComplete &&
            d.nextLevelWeight+d.secondLevelWeight.value_or(0.)>tolerance*d.includedWeight;
        if(population)
            text<<"Warning: population cutoff changes the partition sum by more than 0.1%. Increase "
                <<(d.nextJRatio>=d.nextVRatio ? "maximum lower J" : "populated levels and total levels")
                <<" and replot.\n";
        if(finalState)
            text<<"Warning: "<<(d.secondLevelWeight ? "next two final levels add" : "next final level adds")
                <<" more than 0.1% to the intensity. Increase total levels and replot.\n";
        text<<"These increments do not bound the full tail. Check larger limits for convergence.\n";
        return population || finalState || !d.jCheckComplete || !d.levelCheckComplete;
    }
    const char* method(DerivativeMethod m) {
        switch(m) {
        case DerivativeMethod::Analytical: return "analytical";
        case DerivativeMethod::Numerical: return "numerical";
        case DerivativeMethod::Compare: return "analytical and numerical";
        case DerivativeMethod::GradientDifference: return "semi-analytical, differences of analytical gradients";
        default: return "off";
        }
    }
    void history(std::ostream& text,const OptimizationResult& opt) {
        text<<"Accepted steps "<<(opt.history.empty()?0:opt.history.size()-1)<<", rejected "<<opt.rejectedSteps
            <<", evaluations "<<opt.evaluations<<"\nEnergy   change   max gradient   RMS gradient   max step   overlap\n";
        for(const auto& step:opt.history)
            text<<step.totalHartree<<"  "<<step.energyChange<<"  "<<step.maxGradient<<"  "
                <<step.rmsGradient<<"  "<<step.maxDisplacement<<"  "<<step.stateOverlap<<'\n';
    }

    using Lines = std::vector<Spectral::WeightedLine>;
    using Shape = Spectral::ElectronicSpectrum::LineShape;
    constexpr double coverageWarning=.99;

    double integrated(const Lines& lines) {
        double sum=0.;
        for(const auto& l:lines) sum+=l.weight;
        if(!std::isfinite(sum)) throw std::runtime_error("Non-finite integrated band weight.");
        return sum;
    }

    void coverage(std::ostream& text,double absorption,double emission) {
        text<<"Retained probability before photon-energy filtering   absorption "<<absorption
            <<"   emission "<<emission<<'\n';
        if((std::min)(absorption,emission)<coverageWarning)
            text<<"Warning: low vibrational coverage (<99%). Increase the cutoff and compare totals. "
                  "No tail renormalization.\n";
    }

    // Both observables are integrated before the chart window and stick filters.
    // Comparing successive cutoffs can expose unresolved changes of the strongest peak
    // even when a large fraction of the probability has already been retained.
    template<class Smaller>
    void bandReport(PropertyOutput& out,std::ostream& text,const PropertyDisplay& d,
        const Lines& absorption,const Lines& emission,double pa,double pe,
        const Smaller& smaller,Stop cancel) {
        auto& b=out.bands.emplace();
        b.absorptionProbability=pa;
        b.emissionProbability=pe;
        b.totalOscillatorStrength=integrated(absorption);
        b.totalEmission=integrated(emission);
        coverage(text,pa,pe);
        const bool power=d.observable==Observation::Power;
        text<<"Total oscillator strength "<<b.totalOscillatorStrength
            <<(power?"   Total radiated power (hartree/s) ":"   Total photon rate (1/s) ")
            <<b.totalEmission<<"   before plot filters\n";
        if(d.profile==Shape::Stick) {
            text<<"Select a broadened profile to compare band maxima.\n";
            return;
        }
        check(cancel);
        b.maxima=Spectral::CompareBands(absorption,emission,d.profile,d.widthCm,d.rangeEV,cancel);
        const auto& peaks=*b.maxima;
        text<<"Band comparison in cm^-1   absorption and "<<(power?"radiated power":"photon rate")
            <<"   "<<(d.profile==Shape::Gaussian?"Gaussian":"Lorentzian")<<" FWHM "<<d.widthCm<<'\n';
        if(!peaks.diagnostic.empty()) text<<peaks.diagnostic<<'\n';
        if(!peaks.shiftCm) return;
        text<<"Absorption maximum "<<peaks.absorptionCm<<"   emission maximum "<<peaks.emissionCm
            <<"\nPeak-to-peak Stokes shift "<<*peaks.shiftCm<<" cm^-1   grid change "<<peaks.gridErrorCm<<" cm^-1\n";
        const auto previous=smaller();
        if(previous && previous->shiftCm) {
            b.cutoffChangeCm=(std::max)(std::abs(peaks.absorptionCm-previous->absorptionCm),
                                       std::abs(peaks.emissionCm-previous->emissionCm));
            text<<"Largest peak change vs one fewer quantum or level "<<*b.cutoffChangeCm<<" cm^-1\n";
            if(*b.cutoffChangeCm>d.widthCm*.05)
                text<<"Warning: peak positions are sensitive to the vibrational cutoff. Increase it and recheck.\n";
        } else text<<"Peak stability at a smaller cutoff could not be verified. Increase the cutoff and recheck.\n";
    }

    Lines radialLines(const std::vector<RadialTransition>& transitions,int nl,int nu) {
        Lines lines;
        for (const auto& t:transitions)
            if(t.lowerV<nl && t.upperV<nu) lines.push_back({t.energyHartree,t.weight});
        return lines;
    }
}

std::string GeometryXYZ(const Systems::Molecule& m,GeometryUnit unit) {
    if (unit!=GeometryUnit::Bohr && unit!=GeometryUnit::Angstrom)
        throw std::invalid_argument("Specify XYZ units.");
    if (m.atoms.empty()) throw std::invalid_argument("Cannot export an empty geometry.");
    std::ostringstream stream;
    stream.imbue(std::locale::classic());
    stream<<std::setprecision(std::numeric_limits<double>::max_digits10)<<m.atoms.size()<<'\n'
        <<(unit==GeometryUnit::Bohr?"Bohr":"Angstrom")<<'\n';
    for (const auto& a:m.atoms) {
        const auto p=a.position*(unit==GeometryUnit::Bohr ? 1. : Bohr);
        const auto name=a.Z ? Chemistry::ChemUtils::GetAtomNameForZ(a.Z) : "Unknown";
        if(name=="Unknown" || !std::isfinite(p.X) || !std::isfinite(p.Y) || !std::isfinite(p.Z))
            throw std::invalid_argument("Invalid XYZ atom or position.");
        stream<<name<<' '<<p.X<<' '<<p.Y<<' '<<p.Z<<'\n';
    }
    return stream.str();
}

PropertyResult CalculateProperties(const PropertyJob& j,Stop cancel,
    const std::function<void(const OptimizationStep&)>& progress)
{
    check(cancel);
    const auto& s=j.surface;
    PropertyResult result;
    result.job=j;
    const auto x=CoordinatesBohr(s.molecule);
    result.geometry=MoleculeAt(s,x);
    if(j.massesU.size() && (j.massesU.size()!=x.size()/3 || !j.massesU.allFinite() ||
        j.massesU.minCoeff()<=0.))
        throw std::invalid_argument("Provide one positive isotope mass per atom.");
    OptimizationOptions opt;
    opt.gradient=j.derivatives.gradient;
    opt.differenceStep=j.derivatives.step;
    opt.extrapolate=j.derivatives.extrapolate;
    opt.progress=progress;
    switch(j.task) {
    case PropertyTask::SpinOrbit:
        result.soc=spinOrbit(j,result.geometry,cancel);
        break;
    case PropertyTask::Phosphorescence:
    case PropertyTask::VibronicPhosphorescence: {
        const bool vibronic=j.task==PropertyTask::VibronicPhosphorescence;
        if(vibronic) VibronicStateCount((std::max)(1,int(x.size())-6),j.maxQuanta,true);
        opt.gradient=DerivativeMethod::Numerical;
        result.phosphorescence=CalculatePhosphorescence(s,opt,j.parents,j.soc,vibronic,j.massesU,cancel);
        result.geometry=result.phosphorescence->tripletGeometry;
        break;
    }
    case PropertyTask::Energy:
        result.derivatives.emplace();
        result.derivatives->center=EvaluateSurface(s,x,nullptr,cancel);
        result.derivatives->field=result.derivatives->center.field;
        result.derivatives->maxResidual=result.derivatives->center.residual;
        result.derivatives->evaluations=1;
        break;
    case PropertyTask::Derivatives:
        result.derivatives=Differentiate(s,x,j.derivatives,cancel);
        break;
    case PropertyTask::Optimize:
    case PropertyTask::AnharmonicIR:
    case PropertyTask::Infrared: {
        const auto& r=j.derivatives;
        if (j.task!=PropertyTask::Optimize && (r.hessian==DerivativeMethod::None ||
            r.dipoleJacobian==DerivativeMethod::None))
            throw std::invalid_argument("IR needs both a Hessian and a dipole Jacobian.");
        if(j.task==PropertyTask::AnharmonicIR) {
            ValidateForceFieldOptions(j.forceField);
            if(r.gradient==DerivativeMethod::None || s.method==PostHFMethod::CIS || s.quantity!=CIScanQuantity::GroundTotal)
                throw std::invalid_argument("Choose a ground state and gradient for anharmonic IR.");
            if(j.forceField.modes.empty() && x.size()-6>maxAnharmonicModes)
                throw std::length_error("Select up to eight active modes for anharmonic IR.");
            if(x.size()<6 || std::any_of(j.forceField.modes.begin(),j.forceField.modes.end(),
                                         [&](int k){return k>=x.size()-5;}))
                throw std::invalid_argument("Active vibrational mode is out of range.");
        }
        ValidateDerivativeRequest(s,r);
        result.optimization=OptimizeGeometry(s,opt,cancel);
        if(!result.optimization->converged) throw std::runtime_error(result.optimization->diagnostic);
        const auto& point=result.optimization->point;
        result.geometry=MoleculeAt(s,point.coordinates);
        result.derivatives=Differentiate(s,point,r,cancel);
        if(j.task==PropertyTask::AnharmonicIR) {
            const auto& eq=*result.derivatives;
            const auto modes=AnalyzeVibrations(result.geometry,eq.hessian,eq.dipoleJacobian,j.massesU);
            result.forceField=BuildAnharmonicField(s,eq,modes,j.forceField,cancel);
        }
        break;
    }
    case PropertyTask::Relaxation:
        result.relaxation=CalculateRelaxation(s,opt,cancel,j.massesU,nullptr,j.maxQuanta,false,j.mixModes);
        result.geometry=MoleculeAt(s,result.relaxation->excited.point.coordinates);
        break;
    case PropertyTask::RadialIR:
    case PropertyTask::RadialEmission: {
        bool excited=s.method==PostHFMethod::CIS || s.quantity==CIScanQuantity::ExcitedTotal;
        if (excited!=(j.task==PropertyTask::RadialEmission))
            throw std::invalid_argument("Choose a ground state for IR or a tracked excited root for emission.");
        if (j.radiiBohr.size()>maxRadialGridPoints) throw std::length_error("At most 16386 radial grid points.");
        if (j.levels>maxRadialLevels || (excited && j.upperLevels>maxRadialLevels))
            throw std::length_error("Request at most 2048 radial levels per surface.");
        if (j.levels<1 || j.levels>j.radiiBohr.size()-2 ||
            (excited && (j.upperLevels<0 || j.upperLevels>j.radiiBohr.size()-2)) ||
            (!excited && (j.populatedLevels<1 || j.populatedLevels>=j.levels || j.maxJ<0 || j.maxJ>10000)))
            throw std::invalid_argument(excited ? "Check lower and upper radial level counts." :
                "Check radial levels, populated lower levels and maximum J.");
        result.curve=ScanDiatomic(s,j.radiiBohr,cancel,j.massesU);
        break;
    }
    default: throw std::invalid_argument("Unknown property calculation");
    }
    check(cancel);
    return result;
}

PropertyOutput PresentProperties(const PropertyResult& result,const PropertyDisplay& display,Stop cancel) {
    check(cancel);
    if(!(display.temperatureK>=0. && std::isfinite(display.temperatureK) &&
         display.irNoiseFloor>=0. && std::isfinite(display.irNoiseFloor)))
        throw std::invalid_argument("Use a nonnegative finite temperature and IR noise floor.");
    const auto& job=result.job;
    const auto& spec=job.surface;
    PropertyOutput out;
    bool darkIR=false;
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text<<std::setprecision(12);
    const auto& m=result.geometry;
    if(job.task==PropertyTask::AnharmonicIR) {
        if(!result.forceField || !result.derivatives || !result.derivatives->hessian.size())
            throw std::invalid_argument("Missing anharmonic force field or equilibrium derivatives.");
        if(display.resolveRotation) throw std::invalid_argument("Anharmonic IR reports vibrational bands at J=0.");
        if(display.massesU.size()) {
            const auto masses=job.massesU.size()?job.massesU:IsotopeMasses(m);
            if(display.massesU.size()!=masses.size() || !display.massesU.isApprox(masses,1.e-12))
                throw std::invalid_argument("Recalculate the anharmonic force field after changing isotope masses.");
        }
    }
    const bool correctedCAS=spec.method && CorrectCAS(*spec.method,spec.ci);
    if(spec.method) {
        const std::wstring name=PostHFName(*spec.method);
        text<<std::string(name.begin(),name.end())<<"   ";
        if(correctedCAS) {
            const std::wstring label=CIText::correctionName(spec.ci.correction);
            text<<std::string(label.begin(),label.end())<<"   ";
        }
    }
    if(spec.scalarCorrection) text<<"First-order mass-velocity and Darwin   ";
    text<<(spec.restricted?"RHF":"UHF")<<"   "<<m.alphaElectrons<<" alpha, "<<m.betaElectrons
        <<" beta   "<<m.CountNumberOfContractedGaussians()<<" AOs\n";
    if(spec.method && IsCI(*spec.method)) {
        const auto& ci=spec.ci;
        if (*spec.method!=PostHFMethod::FCI) {
            text<<"Inactive orbitals (1-based)";
            for(int i:ci.inactive) text<<' '<<i+1;
            text<<"   active";
            for(int i:ci.active) text<<' '<<i+1;
            text<<'\n';
        }
        if (*spec.method==PostHFMethod::CASSCF) {
            text<<"CASSCF weights";
            for(double w:ci.weights) text<<' '<<w;
            text<<"   fixed orbitals (1-based)";
            for(int i:ci.frozen) text<<' '<<i+1;
            text<<'\n';
        }
    }
    if ((correctedCAS || spec.scalarCorrection) &&
        ((result.derivatives && result.derivatives->center.root) || result.relaxation ||
         job.task==PropertyTask::RadialEmission))
        text<<"Transition dipoles use uncorrected CI parent states.\n";
    const bool power=display.observable==Observation::Power;
    const bool absorption=display.observable==Observation::Absorption ||
        (display.observable==Observation::Default && result.soc.has_value());
    const char* emission=power ? "Radiated power (hartree/s)" : "Photons/s";
    if(result.derivatives) {
        const auto& r=*result.derivatives;
        const auto& p=r.center;
        solverReport(text,p.cisAlgorithm);
        text<<"Total energy "<<p.totalHartree<<" hartree    max residual "<<r.maxResidual
            <<"    evaluations "<<r.evaluations<<"\n";
        if(p.root) text<<"Root "<<p.root<<"   overlap "<<p.stateOverlap<<"    gap "<<p.gapHartree
            <<" hartree\nTransition dipole (au) "<<p.transitionDipole.transpose()<<'\n';
        if (spec.scalarCorrection) text<<"Parent "<<p.totalHartree-p.massVelocity-p.darwin
            <<"   mass-velocity "<<p.massVelocity<<"   Darwin "<<p.darwin<<" hartree\n";
        if(p.dipoleSource!=DipoleSource::Unavailable) {
            const char* labels[]={"","HF","CI","HF approximation","CI parent approximation",
                                  "Finite-field","Relaxed MP2"};
            text<<"Permanent dipole (au), "<<labels[int(p.dipoleSource)]<<"   "<<p.dipole.transpose()<<'\n';
        }
        fieldReport(text,spec,r.field);
        if (r.step) text<<"Step "<<r.step<<" bohr"<<(job.derivatives.extrapolate?" and half step, extrapolated":"")
            <<"   minimum state overlap "<<r.minimumStateOverlap<<'\n';
        sensitivity(text,"Gradient (hartree/bohr)",r.gradientSensitivity);
        sensitivity(text,"Hessian (hartree/bohr^2)",r.hessianSensitivity);
        sensitivity(text,"Dipole Jacobian (au)",r.dipoleSensitivity);
        if(r.gradient.size()) text<<"Gradient (hartree/bohr), "<<method(job.derivatives.gradient)<<"\n"
            <<Eigen::Map<const Eigen::Matrix<double,3,Eigen::Dynamic>>(r.gradient.data(),3,r.gradient.size()/3).transpose()<<'\n';
        comparison(text,"Gradient",r.gradientComparison);
        if (r.gradientParts) {
            const auto& g=*r.gradientParts;
            text<<"Analytical gradient components (hartree/bohr), atom-major xyz\n"
                <<"Core    ERI    Pulay    Nuclear\n";
            for(Eigen::Index i=0;i<g.core.size();++i)
                text<<g.core[i]<<"  "<<g.eri[i]<<"  "<<g.pulay[i]<<"  "<<g.nuclear[i]<<'\n';
        }
        if(result.optimization) history(text,*result.optimization);
        if(r.hessian.size()) {
            const auto modes=AnalyzeVibrations(m,r.hessian,r.dipoleJacobian,
                display.massesU.size()?display.massesU:job.massesU);
            const bool stationary=r.gradient.size() && r.gradient.cwiseAbs().maxCoeff()<1.e-5;
            if(!modes.frequenciesCm.size()) text<<"No internal vibrational modes.\n";
            else if(!stationary) text<<"Stationarity unverified. These curvatures are diagnostic only.\n";
            else if(modes.imaginary) text<<"Negative internal curvature. This is not a minimum.\n";
            else if(modes.marginal || modes.borderlineLinear) text<<"Marginal modes or uncertain linearity. Check convergence.\n";
            else text<<"Minimum verified by internal curvatures.\n";
            const auto unit=display.absoluteIR ? IRIntensityUnit::KmPerMol : IRIntensityUnit::Relative;
            const auto& intensities=display.absoluteIR ? modes.intensitiesKmPerMol : modes.intensities;
            if(job.task==PropertyTask::AnharmonicIR) text<<"Harmonic reference\n";
            text<<"Masses (u) "<<modes.massesU.transpose()<<"\nRigid rank "<<modes.rigidRank
                <<"   ZPE (positive modes, hartree) "<<modes.zpeHartree<<"\nRotational constants (cm^-1) "
                <<modes.rotationalCm.transpose()<<"\nMode   cm^-1 (negative means imaginary)";
            if(intensities.size()) text<<(display.absoluteIR ? "   IR intensity (km/mol)" : "   relative IR intensity");
            text<<'\n';
            for(int i=0;i<modes.frequenciesCm.size();++i) {
                text<<i+1<<"   "<<modes.frequenciesCm[i];
                if(intensities.size()) text<<"   "<<intensities[i];
                text<<'\n';
            }
            if(job.task==PropertyTask::AnharmonicIR)
                darkIR=anharmonicReport(out,text,result,display,cancel);
            else if(modes.frequenciesCm.size() && r.dipoleJacobian.size() && stationary &&
                !modes.imaginary && !modes.marginal && !modes.borderlineLinear) {
                out.ordinate=display.absoluteIR ? "IR intensity (km/mol)" : "IR intensity (relative)";
                // Decide on whole fundamentals before splitting them. A weak
                // rotational component of a bright band must survive.
                darkIR=modes.intensities.size() && modes.intensities.maxCoeff()<=display.irNoiseFloor;
                if(display.resolveRotation) {
                    rotorReport(text,spec,display,&modes);
                    const bool linear=modes.rotor==Rotor::Linear;
                    const bool axial=display.rotor.usesCoriolis(modes.frequenciesCm.size());
                    text<<"Mode   branch   lower J,sublevel   upper J,sublevel   cm^-1   "
                        <<(display.absoluteIR ? "IR intensity (km/mol)" : "relative intensity")<<"   lower parity";
                    if(linear) text<<"   upper bend parity";
                    if(axial) text<<"   lower K   upper K";
                    text<<'\n';
                    const auto bands=RotationalBands(modes,display.temperatureK,cancel,
                        display.evenSpinWeight,display.oddSpinWeight,unit,display.rotor);
                    out.lines.reserve(bands.size());
                    for (const auto& t:bands) {
                        check(cancel);
                        const char branch=t.upperJ<t.lowerJ?'P':t.upperJ>t.lowerJ?'R':'Q';
                        out.lines.push_back({t.wavenumberCm/Spectral::wavenumberPerHartree,t.weight});
                        text<<t.mode+1<<"   "<<branch<<"   "<<t.lowerJ<<','<<t.lowerSublevel
                            <<"   "<<t.upperJ<<','<<t.upperSublevel<<"   "<<t.wavenumberCm<<"   "<<t.weight
                            <<"   "<<(t.exchangeParity>0 ? "+" : t.exchangeParity<0 ? "-" : "n/a");
                        if(linear) text<<"   "<<(t.upperParity>0 ? "e" : t.upperParity<0 ? "f" : "n/a");
                        if(axial) text<<"   "<<t.lowerK<<"   "<<t.upperK;
                        text<<'\n';
                    }
                } else out.lines=InfraredLines(modes,-1.,cancel,unit);
            }
            text<<"Cartesian displacements (columns)\n"<<modes.cartesianModes<<"\nHessian (hartree/bohr^2), "
                <<method(job.derivatives.hessian)<<"   raw asymmetry "<<r.hessianAsymmetry<<"\n"<<r.hessian<<'\n';
            comparison(text,"Hessian",r.hessianComparison);
        }
        if(r.dipoleJacobian.size()) text<<"Dipole Jacobian (au), "<<method(job.derivatives.dipoleJacobian)
            <<"\n"<<r.dipoleJacobian<<'\n';
        comparison(text,"Dipole Jacobian",r.dipoleComparison);
    }
    if(result.soc) {
        const auto& soc=*result.soc;
        solverReport(text,soc.singletAlgorithm,"CIS singlet");
        solverReport(text,soc.tripletAlgorithm,"CIS triplet");
        auto populations=display.populations;
        if(populations.empty()) {
            SpinOrbitResult thermal;
            thermal.totalHartree=soc.totalHartree;
            thermal.excitationHartree=soc.excitationHartree;
            thermal.degeneracyHartree=soc.degeneracyHartree;
            if(display.temperatureK>0.) thermal.setBoltzmannPopulations(display.temperatureK);
            populations=display.temperatureK>0. ? thermal.populations : soc.populations;
        }
        if(populations.size()!=size_t(soc.totalHartree.size()))
            throw std::invalid_argument("Provide one population per mixed sublevel.");
        // Populations are relative. Scale first so their sum cannot overflow.
        double largest=0.;
        for(double p:populations) {
            if(!(p>=0.) || !std::isfinite(p)) throw std::invalid_argument("Invalid population.");
            largest=(std::max)(largest,p);
        }
        if(!largest) throw std::invalid_argument("At least one population must be positive.");
        for(auto& p:populations) p/=largest;
        const double total=std::accumulate(populations.begin(),populations.end(),0.);
        text<<"One-electron Breit-Pauli SOC   "<<soc.chargeSource<<"\nCharges";
        for(auto z:soc.charges) text<<' '<<z;
        if (job.soc.charge==SpinOrbitCharge::Nuclear)
            text<<"\nUnscreened benchmark. No two-electron screening.";
        text<<"\nHermiticity residual "<<soc.hermiticityResidual<<"   eigenpair residual "<<soc.eigenpairResidual
            <<"\nLevel    hartree    relative cm^-1    population\n";
        for(int i=0;i<soc.totalHartree.size();++i) {
            populations[i]/=total;
            text<<i<<"  "<<soc.totalHartree[i]<<"  "
                <<soc.excitationEnergy(i)*Spectral::wavenumberPerHartree
                <<"  "<<populations[i]<<'\n';
        }
        text<<"Spin-free parent   2S   hartree\n";
        for (const auto& c:soc.parents.components)
            if (c.twiceProjection==c.twiceSpin)
                text<<c.parent<<"  "<<c.twiceSpin<<"  "<<c.totalHartree<<'\n';
        text<<"Parent weights (one row per parent and one column per mixed state)\n"<<soc.parentWeights
            <<"\nLower   upper   cm^-1   strength   f   A (1/s)\n";
        out.ordinate=absorption ? "Oscillator strength" : emission;
        for(const auto& line:soc.lines) {
            check(cancel);
            if(line.lowerState<0 || line.upperState<0 || line.lowerState>=soc.totalHartree.size() ||
               line.upperState>=soc.totalHartree.size())
                throw std::invalid_argument("Invalid SOC line sublevel index.");
            const double weight=absorption ?
                populations[line.lowerState]*line.getOscillatorStrength() :
                populations[line.upperState]*line.getEinsteinA()*(power?line.energy:1.);
            out.lines.push_back({line.energy,weight});
            text<<line.lowerState<<"  "<<line.upperState<<"  "<<line.energy*Spectral::wavenumberPerHartree
                <<"  "<<line.getDipoleStrength()<<"  "<<line.getOscillatorStrength()<<"  "<<line.getEinsteinA()<<'\n';
        }
    }
    if(result.phosphorescence) {
        if(absorption)
            throw std::invalid_argument("Select photon rate or radiated power for phosphorescence.");
        const auto& p=*result.phosphorescence;
        const int cutoff=display.maxQuanta.value_or(job.maxQuanta);
        auto spectrum=PhosphorescenceLines(p,cutoff,power,display.populations,display.massesU,cancel);
        out.lines=std::move(spectrum.lines);
        out.ordinate=emission;
        text<<spectrum.report<<"\nTriplet optimization, numerical derivatives\n";
        history(text,p.triplet);
        if(p.singlet) {
            text<<"Singlet optimization, numerical derivatives\n";
            history(text,*p.singlet);
        }
    }
    if(result.relaxation) {
        const auto& r=*result.relaxation;
        const int cutoff=display.maxQuanta.value_or(r.maxQuanta);
        std::optional<RelaxationSpectrum> recalculated;
        if (cutoff!=r.maxQuanta || (display.massesU.size() &&
            (display.massesU.size()!=r.groundModes.massesU.size() || display.massesU!=r.groundModes.massesU)))
            recalculated=ReweightRelaxation(spec,r,display.massesU,cancel,cutoff);
        const RelaxationSpectrum& original=r;
        const RelaxationSpectrum& bands=recalculated ? *recalculated : original;
        out.ordinate=absorption ? "Oscillator strength" : emission;
        // CalculateProperties stores photon rates. A caller of the lower-level
        // CalculateRelaxation API may instead have retained power weights.
        auto convert=[&](Lines& lines) {
            if(power!=r.radiantPower)
                for(auto& line:lines) {
                    if(power) line.weight*=line.energyHartree;
                    else line.weight/=line.energyHartree;
                }
        };
        out.lines=absorption ? bands.absorptionLines : bands.lines;
        Lines converted;
        if(!absorption) convert(out.lines);
        else if(r.radiantPower) {
            converted=bands.lines;
            convert(converted);
        }
        const auto& emissionLines=absorption ? (r.radiantPower?converted:bands.lines) : out.lines;
        const auto& upper=r.excited.point;
        solverReport(text,upper.cisAlgorithm);
        const auto count=VibronicStateCount(int(bands.groundModes.frequenciesCm.size()),cutoff,r.mixModes);
        text<<"Requested root "<<spec.root<<"   matched at lower minimum "<<r.excitedAtGround.root
            <<"   matched at upper minimum "<<upper.root
            <<"\nSpin <S^2> at upper minimum   lower "<<upper.lowerSpinSquared<<"   upper "<<upper.upperSpinSquared
            <<"\nTransition strength (au) at lower minimum "<<r.excitedAtGround.transitionDipole.squaredNorm()
            <<"   at emitting minimum "<<upper.transitionDipole.squaredNorm()
            <<"\nVertical absorption "<<bands.gaps.absorption<<"   vertical emission "<<bands.gaps.emission
            <<" hartree\nVertical relaxation estimate "<<bands.gaps.relaxation<<" hartree   "
            <<bands.gaps.relaxation*Spectral::wavenumberPerHartree<<" cm^-1"
            <<"\nAdiabatic "<<bands.gaps.adiabatic<<"   0-0 "<<*bands.gaps.zeroZero<<" hartree"
            <<"\n"<<(r.mixModes?"Duschinsky":"IMDHO")<<"   absorption from v=0   emission from v'=0\n"
            <<"Quantum cutoff "<<cutoff<<(r.mixModes?" total":" per mode")
            <<"   candidate states per direction ";
        if(count==(std::numeric_limits<std::size_t>::max)()) text<<"above integer range";
        else text<<count;
        text<<(r.mixModes?"\n":" before pruning products <= 1e-12\n");
        bandReport(out,text,display,bands.absorptionLines,emissionLines,
            bands.absorptionProbability,bands.emissionProbability,[&]() -> std::optional<Spectral::BandMaxima> {
                if(!cutoff) return {};
                auto previous=ReweightRelaxation(spec,r,display.massesU,cancel,cutoff-1);
                convert(previous.lines);
                return Spectral::CompareBands(previous.absorptionLines,previous.lines,display.profile,
                    display.widthCm,display.rangeEV,cancel);
            },cancel);
        text
            <<"\nGround and excited totals at lower minimum "<<r.ground.point.totalHartree<<"  "
            <<r.excitedAtGround.totalHartree<<"\nAt upper minimum "<<r.groundAtExcitedHartree
            <<"  "<<r.excited.point.totalHartree<<"\nIsotope masses (u)\n"<<bands.groundModes.massesU.transpose()
            <<"\nGround and excited zero-point energies (hartree) "<<bands.groundModes.zpeHartree<<"  "
            <<bands.excitedModes.zpeHartree<<"\nFrequencies (cm^-1)\n"
            <<bands.groundModes.frequenciesCm.transpose()<<"\n"<<bands.excitedModes.frequenciesCm.transpose()
            <<"\nHuang-Rhys factors\n"<<bands.displacement.huangRhys.transpose()<<'\n';
        if(bands.transform) {
            text<<"Duschinsky J\n"<<bands.transform->J<<"\nK\n"<<bands.transform->K.transpose();
            if(absorption) text<<"\nFranck-Condon factors for absorption from v=0\n"<<bands.absorptionFactors<<'\n';
            else text<<"\nFranck-Condon factors for emission from v'=0\n"<<bands.factors->factors<<'\n';
        }
        text<<"Excited Cartesian gradient at lower minimum (hartree/bohr)\n"<<r.verticalGradient.transpose()
            <<"\nGround Cartesian Hessian at lower minimum (hartree/bohr^2)\n"<<r.groundHessian
            <<"\nExcited Cartesian Hessian at upper minimum (hartree/bohr^2)\n"<<r.excitedHessian<<'\n';
        text<<"Lower geometry\n"<<GeometryXYZ(MoleculeAt(spec,r.ground.point.coordinates),GeometryUnit::Bohr);
        history(text,r.ground);
        text<<"Excited relaxation\n";
        history(text,r.excited);
    }
    if(result.curve) {
        // Re-express a saved ionic dipole for the displayed isotopologue
        // without changing the original scan, even for equal reduced masses.
        auto curve=*result.curve;
        if(!curve.cisAlgorithms.empty()) {
            const auto dense=std::count(curve.cisAlgorithms.begin(),curve.cisAlgorithms.end(),Spectral::CISAlgorithm::Dense);
            if(dense && dense<curve.radiiBohr.size())
                text<<"CIS eigensolver Dense at "<<dense<<" points, Davidson-Liu at "
                    <<curve.radiiBohr.size()-dense<<" points\n";
            else solverReport(text,curve.cisAlgorithms.front());
        }
        double mass=curve.reducedMass;
        if(display.massesU.size()) {
            const auto& u=display.massesU;
            if (u.size()!=2 || !(u.minCoeff()>0.) || !std::isfinite(u.sum()))
                throw std::invalid_argument("Specify two positive masses.");
            mass=ElectronMassesPerU*(u[0]/u.sum())*u[1];
            const double charge=double(m.atoms[0].Z)+m.atoms[1].Z-m.ElectronsNumber();
            if (charge && job.task==PropertyTask::RadialIR) {
                const auto old=job.massesU.size()?job.massesU:IsotopeMasses(m);
                // Along the 0->1 axis the origin moves by (f_new-f_old) R.
                // In atomic units mu(new origin) = mu(old origin) - Q delta.
                const double shift=u[1]/u.sum()-old[1]/old.sum();
                curve.permanentDipole-=charge*shift*curve.radiiBohr;
            }
        }
        const auto masses=display.massesU.size()?display.massesU:
            (job.massesU.size()?job.massesU:IsotopeMasses(m));
        text<<"Radial DVR   masses (u) "<<masses.transpose()<<"   reduced mass "<<mass<<" electron masses\n";
        if(curve.approximateDipole) text<<"Parent dipole approximation\n";
        if(spec.dipoleMethod==DipoleMethod::RelaxedMP2) text<<"Relaxed MP2 permanent dipoles\n";
        fieldReport(text,spec,curve.field);
        std::vector<RadialTransition> transitions;
        if(job.task==PropertyTask::RadialIR) {
            out.ordinate="Radial IR (relative)";
            const int levels=display.levels.value_or(job.levels);
            const int populated=display.populatedLevels.value_or(job.populatedLevels);
            const int maxJ=display.maxJ.value_or(job.maxJ);
            if(display.radialModel!=RadialModel::DVR && display.radialModel!=RadialModel::Compare &&
               display.radialModel!=RadialModel::Fitted)
                throw std::invalid_argument("Unknown radial line model.");
            if(display.radialModel!=RadialModel::DVR) out.radialFit.emplace();
            rotorReport(text,spec,display);
            text<<"Total levels "<<levels<<"   populated levels "<<populated<<"   maximum lower J "<<maxJ
                <<"\nSigned dipoles about the center of mass (atom 1 to 2).\n";
            auto& diagnostics=out.radialIR.emplace();
            transitions=RadialInfrared(curve,mass,levels,populated,maxJ,display.temperatureK,cancel,
                display.evenSpinWeight,display.oddSpinWeight,&diagnostics,out.radialFit ? &*out.radialFit : nullptr,
                display.radialAlgorithm);
            solverReport(text,diagnostics.algorithm,"Radial",diagnostics.products,diagnostics.restarts);
            out.radialCutoffWarning=radialConvergence(text,diagnostics);
            if(out.radialFit) radialFitReport(text,*out.radialFit,display.radialModel==RadialModel::Fitted);
        } else {
            const int nl=display.levels.value_or(job.levels);
            const int nu=display.upperLevels.value_or(job.upperLevels ? job.upperLevels : nl);
            if(nl<1 || nu<1 || nl>curve.radiiBohr.size()-2 || nu>curve.radiiBohr.size()-2)
                throw std::invalid_argument("Check lower and upper radial level counts.");
            const auto lower=SolveRadial(curve.radiiBohr,curve.lowerHartree,mass,nl,0,cancel,1.e-6,display.radialAlgorithm);
            const auto upper=SolveRadial(curve.radiiBohr,curve.upperHartree,mass,nu,0,cancel,1.e-6,display.radialAlgorithm);
            out.radialEmissionAlgorithms=std::array{lower.algorithm,upper.algorithm};
            if(lower.algorithm==upper.algorithm)
                solverReport(text,lower.algorithm,"Radial",lower.products+upper.products,lower.restarts+upper.restarts);
            else {
                solverReport(text,lower.algorithm,"Lower radial",lower.products,lower.restarts);
                solverReport(text,upper.algorithm,"Upper radial",upper.products,upper.restarts);
            }
            const auto overlaps=RadialOverlaps(lower,upper);
            out.ordinate=absorption ? "Oscillator strength" : emission;
            auto up=VibronicAbsorption(lower,upper,curve.transitionDipole);
            auto down=VibronicEmission(lower,upper,curve.transitionDipole,{},power);
            text<<"Requested root "<<spec.root<<"   J = 0   absorption from v=0   emission from v'=0\n"
                <<"Lower levels "<<nl<<"   upper levels "<<nu<<"   0-0 "
                <<upper.energiesHartree[0]-lower.energiesHartree[0]<<" hartree\n";
            bandReport(out,text,display,radialLines(up,nl,nu),radialLines(down,nl,nu),
                overlaps.row(0).squaredNorm(),overlaps.col(0).squaredNorm(),
                [&]() -> std::optional<Spectral::BandMaxima> {
                    if(nl<2 || nu<2) return {};
                    return Spectral::CompareBands(radialLines(up,nl-1,nu-1),radialLines(down,nl-1,nu-1),
                        display.profile,display.widthCm,display.rangeEV,cancel);
                },cancel);
            transitions=absorption ? std::move(up) : std::move(down);
            text<<"J = 0 radial overlaps\n"<<overlaps<<"\nWeight in "<<out.ordinate<<'\n';
        }
        text<<"Lower v,J   upper v,J   cm^-1    strength    weight";
        if(out.radialFit) text<<"    DVR cm^-1    fit cm^-1    fit - DVR cm^-1";
        text<<'\n';
        double maximumError=0.;
        for (const auto& t:transitions) {
            check(cancel);
            const double dvr=t.energyHartree*Spectral::wavenumberPerHartree;
            double fit=0.;
            if(out.radialFit) {
                fit=out.radialFit->transitionCm(t.lowerV,t.upperV,t.lowerJ,t.upperJ);
                maximumError=(std::max)(maximumError,std::abs(fit-dvr));
            }
            const bool useFit=out.radialFit && display.radialModel==RadialModel::Fitted;
            if(useFit && !(fit>0.))
                throw std::runtime_error("Nonpositive fitted frequency. Reduce the fit range or use DVR positions.");
            out.lines.push_back({useFit ? fit/Spectral::wavenumberPerHartree : t.energyHartree,t.weight});
            text<<t.lowerV<<','<<t.lowerJ<<"   "<<t.upperV<<','<<t.upperJ<<"   "
                <<(useFit ? fit : dvr)<<"   "<<t.dipoleStrength<<"   "<<t.weight;
            if(out.radialFit) text<<"   "<<dvr<<"   "<<fit<<"   "<<fit-dvr;
            text<<'\n';
        }
        if(out.radialFit) text<<"Maximum line |fit - DVR| "<<maximumError<<" cm^-1\n";
        text<<"R (bohr)   lower E   [upper E]   dipole (au)   overlap";
        if(curve.matchedRoots.size()) text<<"   matched root   lower <S^2>   upper <S^2>";
        text<<'\n';
        for (int i=0;i<curve.radiiBohr.size();++i) {
            text<<curve.radiiBohr[i]<<"  "<<curve.lowerHartree[i]<<"  ";
            if(curve.upperHartree.size()) text<<curve.upperHartree[i]<<"  "<<curve.transitionDipole.row(i);
            else text<<curve.permanentDipole[i];
            text<<"  "<<curve.stateOverlap[i];
            if(curve.matchedRoots.size()) text<<"  "<<curve.matchedRoots[i]<<"  "
                <<curve.lowerSpinSquared[i]<<"  "<<curve.upperSpinSquared[i];
            text<<'\n';
        }
    }
    text<<(result.phosphorescence?"Relaxed T1 geometry\n":"Geometry\n")<<GeometryXYZ(m,GeometryUnit::Bohr);
    if (!out.lines.empty()) {
        const double grouping=display.groupingCm ? *display.groupingCm/Spectral::wavenumberPerHartree :
            (result.soc || result.phosphorescence ? job.soc.degeneracyHartree : 0.);
        const bool sticks=display.profile==Spectral::ElectronicSpectrum::LineShape::Stick;
        if (job.task==PropertyTask::RadialIR)
            darkIR=std::all_of(out.lines.begin(),out.lines.end(),[&](const auto& t){
                return t.weight>=0. && t.weight<=display.irNoiseFloor;
            });
        if (darkIR) {
            out.plot.unit=display.unit;
            text<<"No IR intensity above the display noise floor "<<display.irNoiseFloor<<".\n";
        } else out.plot=Spectral::SampleLines(out.lines,display.unit,display.profile,
            display.widthCm/Spectral::wavenumberPerHartree,display.rangeEV,cancel,
            grouping,sticks?display.stickThreshold:0.);
        if(sticks) text<<"Display grouping "<<grouping*Spectral::wavenumberPerHartree
            <<" cm^-1   stick threshold "<<display.stickThreshold<<'\n';
        else text<<(display.profile==Spectral::ElectronicSpectrum::LineShape::Gaussian?"Gaussian":"Lorentzian")
            <<"   FWHM "<<display.widthCm<<" cm^-1\n";
        if(!result.curve && !out.anharmonic && !(result.derivatives && display.resolveRotation)) {
            text<<"Line centers (cm^-1)   "<<out.ordinate<<'\n';
            for(const auto& line:out.lines) {
                check(cancel);
                text<<line.energyHartree*Spectral::wavenumberPerHartree<<"  "<<line.weight<<'\n';
            }
        }
    }
    check(cancel);
    out.report=std::move(text).str();
    return out;
}
}
