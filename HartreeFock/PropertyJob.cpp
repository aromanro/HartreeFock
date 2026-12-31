#include "PropertyJob.h"
#include "CO2Field.h"
#include "WaterField.h"
#include "WaterRotation.h"
#include "WaterCollisions.h"
#include "MolecularCollisions.h"
#include <filesystem>
#include <fstream>
#include "CO2Collisions.h"
#include "CCWorkspace.h"
#include "InfraredMeasurement.h"
#include "IsotopicField.h"
#include "LinearRovibrational.h"
#include "CoupledLinear.h"
#include "SCFCancellation.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include "ChemUtils.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <numeric>
#include <numbers>

namespace HartreeFock {
namespace {
    using Stop=const std::atomic_bool*;

    CollisionMomentOptions momentOptions(const PropertyJob& job) {
        const auto& grid=job.co2Grid ? job.co2Grid : job.waterGrid;
        const bool corrected=grid && (grid->correction || !grid->correctionPath.empty());
        CollisionMomentOptions options;
        options.method=job.moments.method.value_or(corrected ?
            CollisionMomentMethod::Composite : CollisionMomentMethod::MP2);
        options.jobs=job.jobs;
        if(options.method==CollisionMomentMethod::Composite) {
            if(job.momentCorrection) options.correctionBasis=&*job.momentCorrection;
            else if(!job.moments.method && grid && grid->correction) options.correctionBasis=&*grid->correction;
            else throw std::invalid_argument("Provide the CCSD(T) correction basis for collision moments. "
                "Optical field coefficients cannot replace the electronic basis.");
        }
        return options;
    }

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
        if(!f.higherPotential.empty()) {
            text<<"VCI potential coefficients including Taylor factorials (cm^-1)\n";
            for(const auto& [indices,value]:f.higherPotential) {
                for(int index:indices) text<<f.modes[index]+1<<' ';
                text<<"  "<<value<<'\n';
            }
        }
    }

    CoupledRotation couplingOptions(const PropertyDisplay& d,bool linear,int jobs,const PropertyProgress& progress) {
        CoupledRotation c;
        if(d.coupled.states) c.states=d.coupled.states;
        else if(linear) c.states=maxAnharmonicStates;
        c.jobs=jobs;
        c.progress=progress;
        c.coriolis=d.coupled.coriolis;
        return c;
    }

    std::vector<LinearRovibrationalLine> carbonLines(const IsotopicField& model,const AnharmonicSpectrum& s,
        const Eigen::VectorXd& x,const PropertyDisplay& d,bool equivalent,int jobs,const PropertyProgress& progress,
        Stop cancel) {
        if(!d.coupled.enabled) return LinearRovibrationalBands(model.modes,model.field,s,d.temperatureK,equivalent);
        // The electronic surface has zero equilibrium dipole even when
        // isotope substitution moves the center of mass of neutral CO2.
        return CoupledLinearBands(model.modes,model.field,s,x,d.temperatureK,equivalent,
            couplingOptions(d,true,jobs,progress),d.coupled.maxLowerJ.value_or(-1),cancel);
    }

    std::vector<LinearRovibrationalLine> co2RotationReport(PropertyOutput& out,std::ostream& text,const IsotopicField& co2,
                           const Eigen::VectorXd& x,const PropertyDisplay& d,Stop cancel,int jobs,
                           const PropertyProgress& progress) {
        check(cancel);
        auto lines=carbonLines(co2,*out.anharmonic,x,d,true,jobs,progress,cancel);
        check(cancel);
        // Keep the weakest selected line at the heap root. The full line
        // list, including every weak component, still feeds the plot.
        constexpr std::size_t limit=1000;
        std::vector<std::size_t> selected;
        auto stronger=[&](std::size_t a,std::size_t b) {
            return lines[a].weight==lines[b].weight ? a<b : lines[a].weight>lines[b].weight;
        };
        out.lines.reserve(lines.size());
        for(std::size_t i=0;i<lines.size();++i) {
            check(cancel);
            const auto& t=lines[i];
            out.lines.push_back({t.wavenumberCm/Spectral::wavenumberPerHartree,
                                 t.weight*(d.absoluteIR ? IRKmPerMolFactor : 1.)});
            if(selected.size()<limit) selected.push_back(i);
            else {
                if(!stronger(i,selected.front())) continue;
                std::pop_heap(selected.begin(),selected.end(),stronger);
                selected.back()=i;
            }
            std::push_heap(selected.begin(),selected.end(),stronger);
        }
        std::sort(selected.begin(),selected.end());
        text<<"CO2 rovibrational lines   "<<lines.size()
            <<"   equivalent spin-zero oxygen nuclei\n";
        if(!d.coupled.enabled) {
            const auto r=LinearRotorConstants(co2.modes,co2.field);
            text<<"Thermal J cutoff. Calculated constants (cm^-1)   B_e "<<r.equilibriumB<<"   D "<<r.distortionD
                <<"   q "<<r.doublingQ<<"   alpha "<<r.alpha.transpose()<<'\n';
        }
        if(lines.size()>limit) {
            text<<"Report lists the "<<limit<<" strongest rotational lines by integrated intensity. ";
            if(d.infrared.enabled && d.infrared.naturalCO2)
                text<<"The mixture drops components below 1e-10 km/mol before isotope weighting.\n";
            else text<<"All "<<lines.size()<<" lines contribute to the spectrum.\n";
        }
        text<<"Levels are symmetry-resolved within degenerate groups.\n"
            <<"Lower -> upper level   branch   lower J,|l|,parity   upper J,|l|,parity   cm^-1   "
            <<out.ordinate<<'\n';
        for(auto i:selected) {
            check(cancel);
            const auto& t=lines[i];
            const char branch=t.upperJ<t.lowerJ?'P':t.upperJ>t.lowerJ?'R':'Q';
            text<<t.lower<<" -> "<<t.upper<<"   "<<branch<<"   "
                <<t.lowerJ<<','<<t.lowerL<<','<<(t.lowerParity>0?'e':'f')<<"   "
                <<t.upperJ<<','<<t.upperL<<','<<(t.upperParity>0?'e':'f')<<"   "
                <<t.wavenumberCm<<"   "<<out.lines[i].weight<<'\n';
        }
        return lines;
    }

    MolecularCollisionRates molecularRates(std::ostream&,const PropertyResult&,const PropertyDisplay&,
        const CollisionSpecies&,int last,int maxL,Stop,int jobs,const PropertyProgress&);

    void gasLines(std::vector<InfraredLine>& output,const IsotopicField& model,
            const std::vector<LinearRovibrationalLine>& lines,const PropertyDisplay& d,double fraction,
            double cutoff,Stop cancel,const PropertyResult& result,std::ostream& text,int jobs,
            const PropertyProgress& progress) {
        int j=-1,l=0;
        if(d.infrared.co2StateWidths || d.infrared.molecularStateWidths)
            for(const auto& t:lines) {
                j=(std::max)({j,t.lowerJ,t.upperJ});
                l=(std::max)({l,t.lowerL,t.upperL});
            }
        if(d.infrared.molecularWidths) {
            const auto& m=model.modes;
            // Same-isotopologue bath. Spin-zero equivalent oxygens admit
            // only even J in the ground vibrational state.
            CollisionSpecies self{m,*result.molecularParameters,1.,m.massesU[0]==m.massesU[2] ? 0. : 1.};
            const auto rates=molecularRates(text,result,d,self,j,l,cancel,jobs,progress);
            AppendLinearMolecularGasLines(output,lines,m.massesU.sum(),fraction,cutoff,rates,
                                         d.infrared.molecularLineMixing,cancel);
            return;
        }
        std::optional<CO2CollisionRates> rates,foreign;
        if(d.infrared.co2StateWidths) {
            const auto rotor=LinearRotorConstants(model.modes,model.field);
            const double b=rotor.equilibriumB-.5*rotor.alpha.sum();
            rates=CO2SelfCollisions(d.temperatureK,b,j,l,cancel);
            if(d.infrared.co2InNitrogen)
                foreign=CO2NitrogenCollisions(d.temperatureK,b,j,l,CalculatedNitrogenPartner(),cancel);
        }
        AppendCO2Lines(output,lines,model.modes.massesU.sum(),fraction,cutoff,
            rates ? &*rates : nullptr,d.infrared.co2LineMixing,cancel,
            foreign ? &*foreign : nullptr,foreign ? 1.-d.infrared.moleFraction : 0.);
    }

    std::vector<InfraredLine> naturalMixture(PropertyOutput& out,std::ostream& text,const IsotopicField& primary,
            const Eigen::VectorXd& x,const PropertyDisplay& d,Stop cancel,int jobs,const PropertyProgress& progress,
            const std::vector<LinearRovibrationalLine>& mainLines,const PropertyResult& result) {
        std::vector<InfraredLine> mixture;
        double abundance=0.;
        for(const auto& iso:co2::isotopes) abundance+=iso.fraction;
        text<<"Natural CO2. The preceding levels and lines refer to the unweighted 626 isotopologue.\n"
            <<"Species   mole fraction within CO2   mass (u)   omitted population   discarded area (km/mol)\n";
        // Keep a private line list for each solve. Concatenate in isotope
        // order so summation and the exported reports are reproducible.
        constexpr auto count=std::size(co2::isotopes);
        std::array<std::vector<InfraredLine>,count> partial;
        std::array<std::string,count> report;
        const double states=double(out.anharmonic->basis.rows());
        RunSurfaceJobs(jobs,count,(d.coupled.enabled ? 1024. : 256.)*1024*1024+64.*states*states,
            d.infrared.co2StateWidths || d.infrared.molecularWidths ?
                "Isotopologue spectra and collision rates" : "Isotopologue spectra",progress,cancel,
            [&](std::size_t i,Stop halt) {
            const auto& iso=co2::isotopes[i];
            std::ostringstream msg;
            msg.precision(text.precision());
            // A typed 16O mass may be rounded. Select exchange symmetry from
            // the isotope table and use the same mass for both 16O nuclei.
            const bool equivalentEnds=iso.oxygen==co2::isotopes[0].oxygen;
            const double oxygen16=primary.modes.massesU[0];
            const Eigen::Vector3d masses(oxygen16,iso.carbon,equivalentEnds ? oxygen16 : iso.oxygen);
            const double mass=masses.sum(),fraction=iso.fraction/abundance;
            if(d.infrared.molecularWidths) msg<<iso.name<<"   same-isotopologue self bath\n";
            double kept=0.,discarded=0.,omitted=0.;
            auto append=[&](const LinearRovibrationalLine& line) {
                check(halt);
                const double strength=line.weight*IRKmPerMolFactor;
                if(strength<1.e-10) { discarded+=strength; return; }
                kept+=strength;
            };
            if(&iso==co2::isotopes) {
                omitted=out.anharmonic->omittedPopulation;
                for(const auto& line:mainLines) append(line);
                gasLines(partial[i],primary,mainLines,d,fraction,1.e-10,halt,result,msg,1,{});
            } else {
                const auto model=ReweightLinearTriatomic(x,primary.modes,primary.field,masses);
                const auto warm=AnharmonicInfrared(model.field,d.anharmonic,d.temperatureK,halt);
                omitted=warm.omittedPopulation;
                const auto lines=carbonLines(model,warm,x,d,equivalentEnds,1,{},halt);
                for(const auto& line:lines) append(line);
                gasLines(partial[i],model,lines,d,fraction,1.e-10,halt,result,msg,1,{});
            }
            if(discarded>1.e-6*(kept+discarded))
                throw std::runtime_error("Too much IR strength lost in the natural CO2 line cutoff.");
            msg<<iso.name<<"   "<<fraction<<"   "<<mass<<"   "<<omitted<<"   "<<discarded<<'\n';
            if(omitted>.001) msg<<"Warning: increase the populated VCI cutoff for "<<iso.name<<".\n";
            report[i]=msg.str();
        });
        std::size_t total=0;
        for(const auto& part:partial) total+=part.size();
        mixture.reserve(total);
        for(std::size_t i=0;i<count;++i) {
            text<<report[i];
            mixture.insert(mixture.end(),partial[i].begin(),partial[i].end());
        }
        out.lines.clear();
        out.lines.reserve(mixture.size());
        for(const auto& l:mixture)
            out.lines.push_back({l.wavenumberCm/Spectral::wavenumberPerHartree,l.strengthKmPerMol});
        return mixture;
    }

    std::optional<Eigen::Vector3d> opticalDipole(const PropertyResult& result,const NormalModes& modes,
                                               const PropertyDisplay& d,std::ostream& text) {
        if(!d.hermanWallis) {
            text<<"Herman-Wallis off. Fixed transition dipoles.\n";
            return {};
        }
        if(!result.derivatives || result.derivatives->center.dipoleSource==DipoleSource::Unavailable) {
            text<<"Herman-Wallis unavailable without an equilibrium dipole. Using fixed transition dipoles.\n";
            return {};
        }
        double charge=-double(result.geometry.ElectronsNumber());
        for(const auto& atom:result.geometry.atoms) charge+=atom.Z;
        text<<"Herman-Wallis on. First-order centrifugal transition dipoles. "
            <<"The listed J=0 intensities can differ from sums of rotational lines.\n"
            <<"Large J or nearby vibrational levels can require a coupled calculation.\n";
        return result.derivatives->center.dipole-charge*modes.centerBohr;
    }

    bool anharmonicReport(PropertyOutput& out,std::ostream& text,const PropertyResult& result,
                          const NormalModes& modes,const PropertyDisplay& d,Stop cancel,
                          std::vector<InfraredLine>& mixture,std::vector<RotationalLine>& resolved,
                          int jobs,const PropertyProgress& progress) {
        const auto& job=result.job;
        const auto& o=d.anharmonic;
        const bool vpt=o.method==AnharmonicMethod::VPT2;
        std::optional<IsotopicField> co2;
        // Retain the grid's isotope, spin and collision conventions when
        // replacing its optical model by the general coupled solver.
        const bool coupled=d.resolveRotation && d.coupled.enabled;
        const bool customWater=result.waterModes && !SupportsWaterRotation(result.geometry,modes.massesU);
        const bool special=SupportsWaterRotation(result.geometry,modes.massesU) ||
            SupportsCO2Rotation(result.geometry,modes.massesU);
        const bool generalBath=d.infrared.enabled && d.infrared.molecularWidths && !coupled;
        const bool molecular=d.resolveRotation && (customWater || (!result.co2Modes && !result.waterModes &&
            (!special || generalBath)));
        if(coupled && (vpt || d.rotor.custom() || (d.coupled.maxLowerJ && *d.coupled.maxLowerJ<0)))
            throw std::invalid_argument("Choose all-mode VCI without rotor overrides for coupled rotation.");
        if(customWater && d.resolveRotation && !coupled)
            throw std::invalid_argument("For isotope masses on the water grid, select Couple rotation and vibration in Anharmonic.");
        const bool waterRotor=d.resolveRotation && !molecular && SupportsWaterRotation(result.geometry,modes.massesU);
        if(molecular) {
            if(d.infrared.enabled && d.infrared.co2StateWidths)
                throw std::invalid_argument("Calculated CO2 widths require symmetric CO2.");
            if(o.method!=AnharmonicMethod::VCI ||
               result.forceField->modes.size()!=size_t(modes.frequenciesCm.size()))
                throw std::invalid_argument("For molecular rotation select all vibrational modes and VCI.");
        } else if(waterRotor) {
            if(vpt || result.forceField->modes.size()!=3 || d.rotor.custom() ||
               d.evenSpinWeight!=1. || d.oddSpinWeight!=1.)
                throw std::invalid_argument("Water rotation requires VCI with all three modes. "
                    "The H2O rotor and proton spin weights are calculated automatically.");
        } else if(d.resolveRotation) {
            if(o.method!=AnharmonicMethod::VCI || !SupportsCO2Rotation(result.geometry,modes.massesU) ||
               result.forceField->modes!=std::vector<int>{0,1,2,3})
                throw std::invalid_argument("Anharmonic rotation requires VCI with all modes of symmetric H2O "
                    "or neutral linear O-C-O with equal bonds, two 16O ends and 12C or 13C.");
            if(d.rotor.custom() || d.evenSpinWeight!=1. || d.oddSpinWeight!=1.)
                throw std::invalid_argument("CO2 VCI calculates its own rotor constants and nuclear exchange symmetry.");
            co2=result.co2Modes ? IsotopicField{modes,*result.forceField}
                : SymmetrizeLinearTriatomic(CoordinatesBohr(result.geometry),modes,*result.forceField);
        }
        std::optional<IsotopicField> axial;
        if(coupled && !(result.geometry.ElectricField==Vector3D<double>{}))
            throw std::invalid_argument("Coupled rotation requires a field-free molecule.");
        if(coupled && molecular && modes.rotor==Rotor::Linear && modes.massesU.size()==3) {
            axial=SymmetrizeAxialTriatomic(modes,*result.forceField);
            text<<"Projected the two bends and field tensors onto axial symmetry. Ends treated as distinguishable.\n";
        }
        const auto& f=co2 ? co2->field : axial ? axial->field : *result.forceField;
        out.generalRotor=molecular;
        if(progress) progress(vpt ? "Solving VPT2" : "Solving vibrational configuration interaction",0,0);
        out.anharmonic=AnharmonicInfrared(f,o,d.temperatureK,cancel);
        const auto& s=*out.anharmonic;
        out.ordinate=d.absoluteIR ? "IR intensity (km/mol)" : "IR intensity (relative)";
        text<<"\nAnharmonic IR, "<<(vpt ? "VPT2 with resonance mixing" : "VCI")
            <<(coupled ? ", coupled rotation" : co2 ? ", CO2 vibration-rotation" : waterRotor ? ", H2O vibration-rotation" :
               molecular ? ", equilibrium rigid rotor" : ", J=0")
            <<(!vpt && !f.higherPotential.empty() ? ", local sixth-order" : ", local quartic")
            <<" potential and cubic dipole\n";
        // Keep the optical model visible even when the preview elides
        // the middle of a long VCI level and line listing.
        std::optional<WaterCoupling> coupling;
        std::optional<CoupledRotation> general;
        if(coupled) {
            auto& c=general.emplace(couplingOptions(d,modes.rotor==Rotor::Linear,jobs,progress));
            if(result.waterModes) c.permanentDipole=Eigen::Vector3d::UnitY()*result.waterDipole;
            else if(!co2) {
                if(!result.derivatives || result.derivatives->center.dipoleSource==DipoleSource::Unavailable)
                    throw std::invalid_argument("Coupled rotation requires a signed equilibrium dipole.");
                double charge=-double(result.geometry.ElectronsNumber());
                for(const auto& atom:result.geometry.atoms) charge+=atom.Z;
                c.permanentDipole=result.derivatives->center.dipole-charge*modes.centerBohr;
                if(modes.rotor==Rotor::Linear) {
                    const auto axis=modes.axes.col(0);
                    c.permanentDipole=axis.dot(c.permanentDipole)*axis;
                }
            }
            int n=(std::min)(c.states,int(s.levels.size()));
            if(n<2) throw std::invalid_argument("Include at least two coupled VCI states.");
            while(n<int(s.levels.size()) && s.levels[n].energyCm-s.levels[n-1].energyCm<=1.e-6) ++n;
            text<<"Coupled VCI rotation, "<<n<<" states, inertia order "<<c.inertiaOrder
                <<", rotational Coriolis "<<(c.coriolis ? "on" : "off")<<", lower J "
                <<(d.coupled.maxLowerJ ? "through "+std::to_string(*d.coupled.maxLowerJ) : "thermal cutoff")
                <<".\nLine strengths use signed mixed-state moments. The table below describes J=0.\n";
            if(modes.massesU.size()==2) text<<"A single stretch has zero vibrational angular momentum.\n";
            if(n<int(s.levels.size())) text<<"Both levels of bands outside the contraction use independent rotors. "
                <<"Check convergence with more coupled levels.\n";
            if(d.infrared.enabled && (d.infrared.waterStateWidths || d.infrared.co2StateWidths || d.infrared.molecularStateWidths))
                text<<"Collision rates use parent rotor labels.\n";
        } else if(waterRotor && result.waterModes && d.infrared.waterCoupling) {
            auto& c=coupling.emplace();
            c.permanentDipole=Eigen::Vector3d::UnitY()*result.waterDipole;
            c.jobs=jobs;
            c.progress=progress;
            text<<"Coupled H2O rotation, ground to first four excited levels, "
                <<(std::min)(c.states,int(s.levels.size()))<<" VCI states, inertia order "<<c.inertiaOrder
                <<", Coriolis and centrifugal mixing for lower J through "<<c.lowerJLimit(d.temperatureK,modes)
                <<". Higher J uses independent rotors for both ends of each line.\n"
                <<"The vibration table gives J=0 moments. Coupled line strengths include the permanent dipole"
                <<" and can change the band areas. Other bands retain independent rotors.\n";
        } else if(waterRotor) text<<"No centrifugal distortion or off-diagonal rotational Coriolis coupling.\n";
        if(co2) text<<"D-infinity-h symmetrized force field and dipoles. Harmonic frequencies (cm^-1) "
                    <<f.frequenciesCm.transpose()<<"\nSymmetrized Cartesian displacements (columns)\n"
                    <<co2->modes.cartesianModes<<'\n';
        text<<"Active harmonic modes";
        for(int k:f.modes) text<<"  "<<k+1;
        text<<'\n';
        if(!result.co2Modes && !result.waterModes) text<<"Dimensionless step "<<job.forceField.step
            <<(f.numerical ? ", energy and dipole differences" : ", Hessian and dipole Jacobian differences")
            <<"\nForce field evaluations "<<f.evaluations<<"   minimum overlap "<<f.minOverlap
            <<"   max SCF residual "<<f.maxResidual<<'\n';
        fieldReport(text,job.surface,f.field);
        if(!result.co2Modes && !result.waterModes && job.forceField.extrapolate)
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
            if(!co2 && !waterRotor && !molecular)
                out.lines.push_back({t.wavenumberCm/Spectral::wavenumberPerHartree,strength});
            text<<label<<"   "<<t.lower<<" -> "<<t.upper<<"   "<<t.wavenumberCm<<"   "<<strength
                <<"   "<<t.dipole.transpose()<<'\n';
        }
        if(s.lines.empty()) text<<"No active anharmonic transitions at these cutoffs.\n";
        if(molecular && general && !s.lines.empty()) {
            const auto x=CoordinatesBohr(result.geometry);
            if(modes.rotor==Rotor::Linear) {
                const auto lines=CoupledLinearBands(axial ? axial->modes : modes,f,s,x,d.temperatureK,false,*general,
                    d.coupled.maxLowerJ.value_or(-1),cancel,d.evenSpinWeight,d.oddSpinWeight);
                for(const auto& t:lines) {
                    const double weight=t.weight*(d.absoluteIR ? IRKmPerMolFactor : 1.);
                    const int band=t.lower*maxAnharmonicStates+t.upper;
                    auto& line=resolved.emplace_back(RotationalLine{band,t.lowerJ,t.upperJ,t.lowerL,t.upperL,
                        t.wavenumberCm,weight,t.lowerParity,t.upperParity});
                    line.opticalAmplitude=double(t.phase);
                }
            } else {
                resolved=CoupledTopBands(modes,f,s,x,d.temperatureK,*general,cancel,d.evenSpinWeight,d.oddSpinWeight,
                    d.absoluteIR ? IRIntensityUnit::KmPerMol : IRIntensityUnit::Relative,d.coupled.maxLowerJ);
            }
            for(const auto& l:resolved) out.lines.push_back({l.wavenumberCm/Spectral::wavenumberPerHartree,l.weight});
            text<<"Coupled rovibrational lines   "<<resolved.size()<<'\n';
            if(!d.infrared.enabled || !d.infrared.molecularStateWidths) {
                std::vector<std::size_t> order(resolved.size());
                std::iota(order.begin(),order.end(),0);
                const auto count=(std::min)(order.size(),size_t(1000));
                std::partial_sort(order.begin(),order.begin()+count,order.end(),
                    [&](auto i,auto j){return resolved[i].weight>resolved[j].weight;});
                text<<"Strongest "<<count<<" components. Parent levels, lower J,sublevel   upper J,sublevel   cm^-1   "
                    <<out.ordinate<<'\n';
                for(std::size_t i=0;i<count;++i) {
                    const auto& l=resolved[order[i]];
                    const bool linear=modes.rotor==Rotor::Linear;
                    text<<(linear ? l.mode/maxAnharmonicStates : s.lines[l.mode].lower)<<" -> "
                        <<(linear ? l.mode%maxAnharmonicStates : s.lines[l.mode].upper)<<"   "
                        <<l.lowerJ<<','<<l.lowerSublevel<<"   "<<l.upperJ<<','<<l.upperSublevel
                        <<"   "<<l.wavenumberCm<<"   "<<l.weight<<'\n';
                }
            }
        } else if(molecular && !s.lines.empty()) {
            if(progress) progress("Resolving VCI rigid-rotor bands",0,0);
            const auto mu=opticalDipole(result,modes,d,text);
            const auto bands=VCIRotorBands(modes,f,s,mu ? CoordinatesBohr(result.geometry) : Eigen::VectorXd{},mu,cancel);
            if(mu) text<<"Intermediate levels limited to the retained VCI space. "
                <<"Omitted couplings within "<<modes.rotationalCm.maxCoeff()<<" cm^-1 (largest rotational constant).\n";
            resolved=RotationalBands(bands,d.temperatureK,cancel,d.evenSpinWeight,d.oddSpinWeight,
                                     d.absoluteIR ? IRIntensityUnit::KmPerMol : IRIntensityUnit::Relative,
                                     d.rotor,LinearPolarization::TransitionDipole);
            for(const auto& l:resolved) out.lines.push_back({l.wavenumberCm/Spectral::wavenumberPerHartree,l.weight});
            text<<"VCI rigid-rotor lines   "<<resolved.size()
                <<"\nEquilibrium constants and transition directions for each vibrational pair."
                <<"\nLine frequencies include rigid rotation. Strengths include stimulated emission."
                <<"\nNo rotation-vibration Coriolis mixing or centrifugal shifts of line centers.\n";
        } else if(waterRotor) {
            if(progress) progress("Resolving water asymmetric-top branches",0,0);
            const auto unit=d.absoluteIR ? IRIntensityUnit::KmPerMol : IRIntensityUnit::Relative;
            auto lines=general ? CoupledTopBands(modes,f,s,CoordinatesBohr(result.geometry),d.temperatureK,
                    *general,cancel,1.,3.,unit,d.coupled.maxLowerJ)
                : WaterRovibrationalBands(modes,f,s,d.temperatureK,cancel,unit,{},CoordinatesBohr(result.geometry),coupling);
            std::optional<WaterCollisionRates> rates;
            if(d.infrared.enabled && d.infrared.molecularStateWidths && !lines.empty()) {
                int last=0;
                for(const auto& l:lines) last=(std::max)({last,l.lowerJ,l.upperJ});
                const auto collisions=molecularRates(text,result,d,{modes,*result.molecularParameters,1.,3.},
                                                     last,0,cancel,jobs,progress);
                if(progress) progress("Assembling molecular water relaxation matrix",0,0);
                if(!general && d.infrared.molecularLineMixing) WaterMolecularPhases(lines,modes,last,cancel);
                mixture=MolecularGasLines(lines,modes.massesU.sum(),collisions,d.infrared.molecularLineMixing,cancel);
            } else if(d.infrared.enabled && d.infrared.waterStateWidths && !lines.empty()) {
                if(progress) progress("Building water collision partner spectrum",0,0);
                const auto abc=WaterRotationalConstants(modes,f,s,CoordinatesBohr(result.geometry)).col(0).eval();
                int last=0;
                for(const auto& l:lines) last=(std::max)({last,l.lowerJ,l.upperJ});
                rates=WaterSelfCollisions(d.temperatureK,std::abs(result.waterDipole),abc,modes.exchangeAxis,
                                          last,cancel,8,jobs,progress);
                if(progress) progress("Assembling water relaxation matrix",0,0);
                mixture=WaterGasLines(lines,modes.massesU.sum(),*rates,d.infrared.waterLineMixing,cancel);
                text<<"H2O self collisions, ground-state rotor A B C (cm^-1) "<<abc.transpose()
                    <<"\nGrid dipole "<<std::abs(result.waterDipole)*DebyePerAtomicUnit<<" D, capture "
                    <<rates->capture<<" cm^-1/atm plus dipole transfer.\n";
            }
            text<<"H2O rovibrational lines   "<<lines.size()
                <<"\nAsymmetric top, equilibrium A B C (cm^-1) "<<modes.rotationalCm.transpose()
                <<(general ? "" : "\nIndependent rotors use second-order VCI averages of inverse Eckart inertia."
                "\nWeak transitions totaling at most 1e-8 of the VCI area use equilibrium constants.")
                <<"\nProton spin weights 1:3 for symmetric:antisymmetric rovibrational states.\n";
            for(const auto& l:lines) out.lines.push_back({l.wavenumberCm/Spectral::wavenumberPerHartree,l.weight});
            const auto count=(std::min)(lines.size(),size_t(1000));
            std::partial_sort(lines.begin(),lines.begin()+count,lines.end(),
                [](const auto& a,const auto& b){return a.weight>b.weight;});
            text<<"Strongest "<<count<<" components, lower -> upper vibrational level, "
                <<"lower J,Ka,Kc   upper J,Ka,Kc   cm^-1   "<<out.ordinate
                <<(rates ? "   HWHM (cm^-1/atm)" : "")<<'\n';
            auto label=[&](int j,int i) { text<<"   "<<j<<','<<(i+1)/2<<','<<j-i/2; };
            for(size_t i=0;i<count;++i) {
                const auto& l=lines[i];
                text<<s.lines[l.mode].lower<<" -> "<<s.lines[l.mode].upper;
                label(l.lowerJ,l.lowerSublevel);
                label(l.upperJ,l.upperSublevel);
                text<<"   "<<l.wavenumberCm<<"   "<<l.weight;
                if(rates) text<<"   "<<rates->width(l.lowerJ*l.lowerJ+l.lowerSublevel,
                                                    l.upperJ*l.upperJ+l.upperSublevel);
                text<<'\n';
            }
        }
        if(co2) {
            if(progress) progress("Resolving rotational branches",0,0);
            auto lines=co2RotationReport(out,text,*co2,CoordinatesBohr(result.geometry),d,cancel,jobs,progress);
            if(d.infrared.enabled && d.infrared.naturalCO2)
                mixture=naturalMixture(out,text,*co2,CoordinatesBohr(result.geometry),d,cancel,jobs,progress,lines,result);
            else if(d.infrared.enabled && (d.infrared.co2StateWidths || d.infrared.molecularStateWidths)) {
                if(progress) progress("Calculating CO2 collision rates",0,0);
                gasLines(mixture,*co2,lines,d,1.,0.,cancel,result,text,jobs,progress);
            }
        }
        tensorReport(text,f);
        return dark;
    }

    double columnDensity(const InfraredOptions& p) {
        // Ideal gas, bar and mm to mol/cm^2.
        return p.pressureBar*1.e5*p.lengthMm*1.e-3*p.moleFraction/(8.31446261815324*p.temperatureK*1.e4);
    }

    NormalModes collisionRotor(const Systems::Molecule& m,const Eigen::VectorXd& masses={}) {
        // Only inertia, principal axes and exchange symmetry are needed.
        const auto d=3*m.atoms.size();
        return AnalyzeVibrations(m,Eigen::MatrixXd::Zero(d,d),{},masses);
    }

    void momentReport(std::ostream& text,const PropertyResult& result) {
        const auto method=result.molecularParameters->momentMethod;
        const auto& job=result.job;
        text<<"Molecular collisions   "<<(job.moments.method ? "" : "Auto selected ")
            <<(method==CollisionMomentMethod::RHF ? "RHF" :
               method==CollisionMomentMethod::MP2 ? "MP2" : "MP2 + [CCSD(T) - MP2]")
            <<" permanent moments and isotropic TDHF response\n"
            <<"Collision basis   "<<(result.geometry.spherical ? "spherical " : "Cartesian ")
            <<(job.molecularBasisName.empty() ? "molecular basis" : job.molecularBasisName)
            <<"   "<<result.geometry.CountNumberOfContractedGaussians()<<" absorber AOs";
        if(result.partnerGeometry)
            text<<"   "<<result.partnerGeometry->CountNumberOfContractedGaussians()<<" partner AOs";
        if(method==CollisionMomentMethod::Composite) {
            const auto& grid=job.co2Grid ? job.co2Grid : job.waterGrid;
            const auto& basis=job.momentCorrectionName.empty() && grid && !job.moments.method ?
                grid->correctionName : job.momentCorrectionName;
            text<<"\nCCSD(T) - MP2 moment correction basis   "<<(basis.empty() ? "supplied basis" : basis);
        }
        text<<'\n';
        if(result.curve) text<<"Collision geometry at the lowest sampled radial energy.\n";
        if(result.co2Modes) text<<"CO2 moments at the MP2 grid center, R = "<<result.mp2RadiusBohr<<" bohr.\n";
        if(result.waterModes) text<<"H2O moments at the optical field minimum.\n";
        text<<"Lab frame at each saved center of mass, atomic units\n";
        auto components=[&](const char* name,const CollisionParameters& response) {
            text<<name<<'\n';
            auto row=[&](const char* label,const Eigen::Vector3d& dipole,const Eigen::Matrix3d& q) {
                text<<label<<" dipole (x y z) "<<dipole.transpose()
                    <<"\nTraceless quadrupole (xx yy zz xy xz yz) "<<q.diagonal().transpose()
                    <<" "<<q(0,1)<<" "<<q(0,2)<<" "<<q(1,2)<<'\n';
            };
            if(method==CollisionMomentMethod::Composite)
                row("MP2",response.mp2DipoleAu,response.mp2QuadrupoleAu);
            row(method==CollisionMomentMethod::Composite ? "Composite" :
                method==CollisionMomentMethod::MP2 ? "MP2" : "RHF",response.dipoleAu,response.quadrupoleAu);
        };
        components("Absorber",*result.molecularParameters);
        if(result.partnerGeometry && result.partnerParameters) {
            components("Partner",*result.partnerParameters);
            text<<"Fixed partner geometry (angstrom)\n"<<GeometryXYZ(*result.partnerGeometry,GeometryUnit::Angstrom);
        }
    }

    MolecularCollisionRates molecularRates(std::ostream& text,const PropertyResult& result,const PropertyDisplay& d,
            const CollisionSpecies& absorber,int last,int maxL,Stop cancel,int jobs,const PropertyProgress& progress) {
        const auto& cell=d.infrared;
        std::optional<NormalModes> bath;
        std::optional<CollisionSpecies> partner;
        if(result.partnerGeometry && result.partnerParameters) {
            bath=collisionRotor(*result.partnerGeometry);
            partner.emplace(CollisionSpecies{*bath,*result.partnerParameters,cell.partnerEvenWeight,cell.partnerOddWeight});
            if(cell.molecularStateWidths && cell.moleFraction<1. && cell.partnerEvenWeight!=cell.partnerOddWeight &&
               bath->rotor!=Rotor::Linear && bath->exchangeAxis<0)
                throw std::invalid_argument("Unequal partner spin weights require a linear rotor or an identified C2 exchange.");
        }
        auto rates=MolecularCollisions(absorber,partner ? &*partner : nullptr,cell.moleFraction,
            cell.temperatureK,last,maxL,cancel,jobs,progress);
        auto describe=[&](const char* name,const CollisionSpecies& s,const PairCapture& pair) {
            const auto& response=s.response;
            text<<name<<"   "<<s.rotor.massesU.sum()<<" u   dipole "<<response.dipoleAu.norm()*DebyePerAtomicUnit
                <<" D   quadrupole norm "<<std::sqrt(2./3.)*response.quadrupoleAu.norm()
                <<" e bohr^2   alpha(0) "<<response.alphaAu<<" bohr^3\n"
                <<"Rigid rotor (cm^-1) "<<s.rotor.rotationalCm.transpose()
                <<"\nC6 (hartree bohr^6) dispersion "<<pair.dispersion<<"   induction "<<pair.induction
                <<"   orientation "<<pair.orientation<<"\nPair capture "<<pair.width<<" cm^-1/atm\n";
        };
        describe("Absorber, self",absorber,rates.self);
        if(partner) {
            describe("Partner, foreign",*partner,rates.foreign);
            text<<"Partner mole fraction "<<1.-cell.moleFraction<<"   partner spin weights "
                <<cell.partnerEvenWeight<<", "<<cell.partnerOddWeight<<'\n';
        }
        text<<"Effective capture "<<rates.capture<<" cm^-1/atm\n";
        if(cell.molecularStateWidths) {
            if(std::none_of(rates.levels.begin(),rates.levels.end(),[](const auto& l){return l.loss>0.;}))
                text<<"No active dipole or quadrupole transfer. Only capture contributes.\n";
            else if(partner && cell.moleFraction<1. && partner->response.dipoleAu.norm()<1.e-10 &&
                    partner->response.quadrupoleAu.norm()<1.e-10)
                text<<"The foreign partner contributes capture only.\n";
        }
        return rates;
    }

    double molecularCell(std::ostream& text,const PropertyResult& result,const PropertyDisplay& d,const PropertyOutput& out,
                         std::vector<InfraredLine>& lines,const std::vector<RotationalLine>& resolved,
                         Stop cancel,const PropertyProgress& progress) {
        const auto& cell=d.infrared;
        const auto& original=result.job.massesU;
        auto p=*result.molecularParameters;
        const auto rotor=collisionRotor(result.geometry,d.massesU.size() ? d.massesU : original);
        if(d.massesU.size()) {
            // An isotope replot translates the origin of the traceless
            // quadrupole. Neutrality leaves the permanent dipole unchanged.
            const Eigen::Vector3d shift=rotor.centerBohr-collisionRotor(result.geometry,original).centerBohr;
            p.quadrupoleAu-=1.5*(shift*p.dipoleAu.transpose()+p.dipoleAu*shift.transpose());
            p.quadrupoleAu.diagonal().array()+=shift.dot(p.dipoleAu);
        }
        int last=-1,maxL=0;
        if(cell.molecularStateWidths) {
            if(resolved.empty()) throw std::invalid_argument("No resolved molecular lines for state widths.");
            for(const auto& l:resolved) {
                last=(std::max)({last,l.lowerJ,l.upperJ});
                if(rotor.rotor==Rotor::Linear) maxL=(std::max)({maxL,l.lowerSublevel,l.upperSublevel});
            }
        }
        const auto rates=molecularRates(text,result,d,{rotor,p,d.evenSpinWeight,d.oddSpinWeight},
                                        last,maxL,cancel,d.jobs,progress);
        if(cell.molecularStateWidths) {
            if(progress) progress("Assembling molecular relaxation matrix",0,0);
            lines=MolecularGasLines(resolved,rotor.massesU.sum(),rates,cell.molecularLineMixing,cancel);
            // Use the original rotor labels. Mixing reorders only the
            // private list of lines passed to the instrument.
            const auto count=(std::min)(size_t(100),resolved.size());
            std::vector<std::size_t> order(resolved.size());
            std::iota(order.begin(),order.end(),0);
            std::partial_sort(order.begin(),order.begin()+count,order.end(),[&](size_t i,size_t j) {
                return resolved[i].weight==resolved[j].weight ? i<j : resolved[i].weight>resolved[j].weight;
            });
            text<<"Strongest "<<count<<" components before mixing\n"
                <<(result.curve || out.anharmonic ? "Lower -> upper" : "Mode")
                <<"   branch   lower J,sublevel   upper J,sublevel   cm^-1   km/mol   HWHM (cm^-1/atm)\n";
            for(size_t k=0;k<count;++k) {
                const auto& l=resolved[order[k]];
                if(result.curve) text<<l.mode/maxRadialLevels<<" -> "<<l.mode%maxRadialLevels;
                else if(out.anharmonic && d.coupled.enabled && rotor.rotor==Rotor::Linear)
                    text<<l.mode/maxAnharmonicStates<<" -> "<<l.mode%maxAnharmonicStates;
                else if(out.anharmonic) {
                    const auto& pair=out.anharmonic->lines.at(l.mode);
                    text<<pair.lower<<" -> "<<pair.upper;
                }
                else text<<l.mode+1;
                text<<"   "<<(l.lowerJ<l.upperJ ? 'R' : l.lowerJ==l.upperJ ? 'Q' : 'P')
                    <<"   "<<l.lowerJ<<','<<l.lowerSublevel<<"   "<<l.upperJ<<','<<l.upperSublevel
                    <<"   "<<l.wavenumberCm<<"   "<<l.weight<<"   "
                    <<rates.width(rates.index(l.lowerJ,l.lowerSublevel),rates.index(l.upperJ,l.upperSublevel))<<'\n';
            }
        }
        return rates.capture;
    }

    void gasCell(PropertyOutput& out,std::ostream& text,const PropertyResult& result,
                 const PropertyDisplay& d,std::vector<InfraredLine>& lines,const std::vector<RotationalLine>& resolved,
                 Stop cancel,int jobs,const PropertyProgress& progress) {
        const auto& cell=d.infrared;
        if(!cell.naturalCO2 && !cell.co2StateWidths && !cell.waterStateWidths && !cell.molecularStateWidths) {
            const auto& masses=d.massesU.size() ? d.massesU : result.job.massesU;
            const double mass=masses.size() ? masses.sum() : IsotopeMasses(result.geometry).sum();
            lines.reserve(out.lines.size());
            for(const auto& l:out.lines) {
                check(cancel);
                lines.push_back({l.energyHartree*Spectral::wavenumberPerHartree,l.weight,mass});
            }
        }
        InfraredMeasurement p;
        p.jobs=jobs;
        p.progress=progress;
        p.temperatureK=cell.temperatureK;
        p.pressureAtm=cell.pressureBar/1.01325;
        p.lorentzHwhmCmPerAtm=cell.co2SelfWidth ? CO2SelfWidth(p.temperatureK) :
            cell.waterSelfWidth ? WaterSelfWidth(p.temperatureK) : cell.hwhmCmPerAtm;
        if(cell.molecularWidths) {
            // Symmetry-resolved water and CO2 have already used the
            // parent quantum numbers to assign state-dependent widths.
            const bool assigned=cell.naturalCO2 || (cell.molecularStateWidths && !lines.empty());
            p.lorentzHwhmCmPerAtm=assigned ? 0. : molecularCell(text,result,d,out,lines,resolved,cancel,progress);
        }
        p.columnMolPerCm2=columnDensity(cell);
        if(cell.sincSquared) p.triangularResolutionCm=cell.resolutionCm;
        else p.instrumentFwhmCm=cell.resolutionCm;
        auto& plot=out.plot;
        plot.unit=Spectral::SpectrumUnit::InverseCentimeter;
        auto range=d.rangeEV.fromEV(plot.unit);
        if(!range.lower || !range.upper) {
            // Auto-window ignores very weak remote hot bands. Every line
            // contributes its wings, including those outside the display.
            double peak=0.,lo=std::numeric_limits<double>::max(),hi=0.;
            for(const auto& l:lines) peak=(std::max)(peak,l.strengthKmPerMol);
            for(const auto& l:lines) if(l.strengthKmPerMol>=peak*1.e-8) {
                lo=(std::min)(lo,l.wavenumberCm);
                hi=(std::max)(hi,l.wavenumberCm);
            }
            const double pad=(std::max)({10.,8.*cell.resolutionCm,20.*p.lorentzHwhmCmPerAtm*p.pressureAtm});
            if(!range.lower) range.lower=(std::max)(0.,lo-pad);
            if(!range.upper) range.upper=hi+pad;
        }
        if(!(range.upper>range.lower && range.lower>=0.))
            throw std::invalid_argument("Check the IR plot window in inverse cm.");
        // The inverse-cm -> eV -> inverse-cm round trip can push an exact
        // integer one ulp upward, adding a spurious detector sample.
        const double requested=(range.upper-range.lower)/cell.sampleStepCm;
        const double intervals=std::ceil(requested*(1.-8.*std::numeric_limits<double>::epsilon()));
        if(!(intervals>=1. && intervals<=1000000.))
            throw std::length_error("Choose a narrower IR window or a coarser spacing (at most one million intervals).");
        const auto count=static_cast<std::size_t>(intervals);
        const double step=(range.upper-range.lower)/intervals;
        std::vector<double> x(count+1);
        for(std::size_t i=0;i<=count;++i) x[i]=range.lower+i*step;
        const auto absorbance=SampleInfrared(lines,x,p,cancel);
        plot.range=range;
        plot.points.reserve(x.size());
        out.ordinate=cell.signal==InfraredSignal::Transmission ? "Transmission" :
            cell.signal==InfraredSignal::Absorbance ? "Absorbance (-log10 T)" : "Absorbed fraction";
        for(std::size_t i=0;i<x.size();++i) {
            const double a=absorbance[i];
            const double y=cell.signal==InfraredSignal::Transmission ? std::exp(-std::numbers::ln10*a) :
                cell.signal==InfraredSignal::Absorbance ? a : -std::expm1(-std::numbers::ln10*a);
            plot.points.emplace_back(x[i],y);
        }
        text<<"\nGas cell, "<<out.ordinate<<"   "<<lines.size()<<" input lines, "<<p.temperatureK
            <<" K   "<<cell.pressureBar<<" bar   mole fraction "<<cell.moleFraction
            <<"   path "<<cell.lengthMm<<" mm\nIdeal gas column "<<p.columnMolPerCm2<<" mol/cm^2";
        if(cell.molecularStateWidths && !lines.empty()) {
            const auto [low,high]=std::minmax_element(lines.begin(),lines.end(),
                [](const auto& a,const auto& b){return a.selfHwhmCmPerAtm<b.selfHwhmCmPerAtm;});
            text<<"\nState-dependent molecular HWHM "<<low->selfHwhmCmPerAtm<<" to "<<high->selfHwhmCmPerAtm
                <<" cm^-1/atm + Doppler\nLine mixing "<<(cell.molecularLineMixing ? "on" : "off")
                <<", same-branch multipole links "
                <<std::count_if(lines.begin(),lines.end(),[](const auto& l){return l.transferFromPrevious!=0.;});
        } else if(cell.naturalCO2 && cell.molecularWidths) {
            text<<"\nDoppler + molecular capture for each isotopologue (see effective widths above).";
        } else if(cell.waterStateWidths && !lines.empty()) {
            const auto [low,high]=std::minmax_element(lines.begin(),lines.end(),
                [](const auto& a,const auto& b){return a.selfHwhmCmPerAtm<b.selfHwhmCmPerAtm;});
            text<<"\nState-dependent H2O HWHM "<<low->selfHwhmCmPerAtm<<" to "<<high->selfHwhmCmPerAtm
                <<" cm^-1/atm + Doppler\nLine mixing "<<(cell.waterLineMixing ? "on" : "off")
                <<", same-branch dipole links "
                <<std::count_if(lines.begin(),lines.end(),[](const auto& l){return l.transferFromPrevious!=0.;});
        } else if(cell.co2StateWidths && !lines.empty()) {
            if(cell.co2InNitrogen) text<<"   N2 balance gas, mole fraction "<<1.-cell.moleFraction;
            const auto [low,high]=std::minmax_element(lines.begin(),lines.end(),
                [](const auto& a,const auto& b){ return a.selfHwhmCmPerAtm<b.selfHwhmCmPerAtm; });
            text<<"\nDoppler + J-dependent CO2 HWHM "<<low->selfHwhmCmPerAtm<<" to "<<high->selfHwhmCmPerAtm
                <<" cm^-1/atm (capture and quadrupole transfer)\nLine mixing "
                <<(cell.co2LineMixing ? "on, same-branch J to J+2" : "off");
        } else text<<"\nDoppler + Lorentz HWHM "<<p.lorentzHwhmCmPerAtm<<" cm^-1/atm"
            <<(cell.co2SelfWidth ? " (calculated CO2 self-capture estimate)" :
               cell.waterSelfWidth ? " (H2O capture estimate using the example composite dipole)" :
               cell.molecularWidths ? " (molecular capture)" : " (specified)");
        text<<"\nBeer-Lambert transmission";
        if(cell.resolutionCm) text<<" convolved with "<<(cell.sincSquared ? "sinc squared, first zero " : "Gaussian, FWHM ")
            <<cell.resolutionCm<<" cm^-1";
        text<<"   spacing "<<step<<" cm^-1\n";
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
                    <<"and angular components totaling less than 4e-12 of each retained band before line factors. "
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
        if(opt.preconditioned)
            text<<"Preconditioned BFGS, one additional analytical RHF starting Hessian\n";
        else if(!opt.preconditionerDiagnostic.empty())
            text<<"Ordinary BFGS, starting Hessian unavailable. "<<opt.preconditionerDiagnostic<<'\n';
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

double CO2SelfWidth(double temperatureK) {
    if(!(temperatureK>0. && std::isfinite(temperatureK)))
        throw std::invalid_argument("Enter a positive absolute temperature.");
    // TDHF dispersion and isotropic capture model in examples/co2/cell.py.
    // <v sigma> varies as T^(1/6), number density per atm varies as 1/T.
    // Spherical TDHF/aug-cc-pVTZ C6 = 142.53282220188652 atomic units.
    return .056154633623578414*std::pow(296.75/temperatureK,5./6.);
}

InfraredOptions CO2CellPreset() {
    InfraredOptions p;
    p.enabled=p.co2SelfWidth=p.sincSquared=p.naturalCO2=true;
    p.hwhmCmPerAtm=CO2SelfWidth(p.temperatureK);
    p.sampleStepCm=.24;
    return p;
}

InfraredOptions WaterCellPreset() {
    InfraredOptions p;
    // Roeske, Birk & Wagner, Zenodo 14756766, spectrum 4. Both curves
    // are compared after an additional 8 cm^-1 Gaussian convolution.
    p.enabled=p.waterSelfWidth=p.waterStateWidths=p.waterLineMixing=p.waterGrid=true;
    p.waterCoupling=true;
    p.temperatureK=294.2;
    p.pressureBar=.003013;
    p.lengthMm=14567.7;
    p.resolutionCm=8.;
    p.sampleStepCm=1.;
    p.hwhmCmPerAtm=WaterSelfWidth(p.temperatureK);
    return p;
}

double WaterSelfWidth(double temperatureK) {
    if(!(temperatureK>0. && std::isfinite(temperatureK)))
        throw std::invalid_argument("Enter a positive absolute temperature.");
    // Hold the collision model fixed across electronic methods. The dipole
    // is from examples/h2o/geometry.csv, composite row.
    // Orientational free energy -mu^4/(3 kT R^6)
    // and complete phase loss inside the classical capture cross section.
    return WaterCaptureWidth(temperatureK,1.839448/DebyePerAtomicUnit);
}

void ValidateInfraredOptions(const InfraredOptions& p) {
    if(p.waterGrid && p.co2Grid) throw std::invalid_argument("Select just one electronic grid.");
    if((p.co2Grid || p.waterGrid) && p.correctionBasis< -1)
        throw std::invalid_argument("Select the correction basis or MP2 only.");
    if(!p.enabled) return;
    auto positive=[](double x) { return x>0. && std::isfinite(x); };
    if(!positive(p.temperatureK) || !positive(p.pressureBar) || !positive(p.moleFraction) ||
       p.moleFraction>1. || !positive(p.lengthMm) || !positive(columnDensity(p)))
        throw std::invalid_argument("Use positive temperature, pressure, path length and mole fraction up to 1.");
    if(!positive(p.sampleStepCm) || !(p.resolutionCm>=0. && std::isfinite(p.resolutionCm)) ||
       !(p.hwhmCmPerAtm>=0. && std::isfinite(p.hwhmCmPerAtm)))
        throw std::invalid_argument("Choose a positive sample spacing and nonnegative collision and instrument widths.");
    if((p.molecularLineMixing && !p.molecularStateWidths) || (p.molecularStateWidths && !p.molecularWidths))
        throw std::invalid_argument("Select molecular widths for state dependence and state widths for line mixing.");
    if(p.molecularWidths) {
        if(p.co2SelfWidth || p.waterSelfWidth)
            throw std::invalid_argument("Use only one collision model. Clear calculated CO2 or H2O widths.");
        if(p.naturalCO2 && !p.co2Grid)
            throw std::invalid_argument("Molecular collisions with natural CO2 require the symmetric CO2 grid.");
        if(p.moments.method && *p.moments.method!=CollisionMomentMethod::RHF &&
           *p.moments.method!=CollisionMomentMethod::MP2 && *p.moments.method!=CollisionMomentMethod::Composite)
            throw std::invalid_argument("Choose Auto, RHF, MP2 or MP2 with a CCSD(T) correction for collision moments.");
        if(p.moleFraction<1. && p.partnerXYZ.find_first_not_of(" \t\r\n")==std::string::npos)
            throw std::invalid_argument("For a mixture enter the balance gas XYZ in angstrom or use mole fraction 1.");
        if(p.molecularStateWidths && !(p.temperatureK>=100. && p.temperatureK<=1000.))
            throw std::invalid_argument("Use 100 to 1000 K for state-dependent molecular widths.");
        if(!(p.partnerEvenWeight>=0. && p.partnerOddWeight>=0. && std::isfinite(p.partnerEvenWeight) &&
             std::isfinite(p.partnerOddWeight) && (p.partnerEvenWeight>0. || p.partnerOddWeight>0.)))
            throw std::invalid_argument("Enter two nonnegative partner spin weights with at least one positive.");
    }
    if(p.co2InNitrogen && (!p.co2StateWidths || p.moleFraction>=1.))
        throw std::invalid_argument("For CO2 in nitrogen enable J-dependent widths and enter a CO2 fraction below 1.");
    if(p.waterSelfWidth && (p.co2SelfWidth || p.naturalCO2 || p.co2Grid || p.moleFraction!=1.))
        throw std::invalid_argument("Calculated water widths require pure H2O. Enter a manual width for a mixture.");
    if((p.waterLineMixing && !p.waterStateWidths) ||
       (p.waterStateWidths && (!p.waterSelfWidth || !p.waterGrid)))
        throw std::invalid_argument("Water line mixing requires state-dependent widths. "
                                    "Select calculated H2O widths and the symmetric water grid.");
    if(p.waterStateWidths) ValidateWaterCollisionTemperature(p.temperatureK);
    if(p.co2SelfWidth && p.moleFraction!=1. && !p.co2InNitrogen)
        throw std::invalid_argument("Select N2 balance gas for CO2 in nitrogen or enter a manual mixture width.");
    if((p.co2LineMixing && !p.co2StateWidths) || (p.co2StateWidths && !p.co2SelfWidth))
        throw std::invalid_argument("Line mixing needs J-dependent widths with calculated CO2 broadening.");
    if(p.co2StateWidths) ValidateCO2CollisionTemperature(p.temperatureK);
    if(p.signal!=InfraredSignal::Transmission && p.signal!=InfraredSignal::AbsorbedFraction &&
       p.signal!=InfraredSignal::Absorbance)
        throw std::invalid_argument("Choose an infrared detector signal.");
}

bool SupportsCO2Rotation(const Systems::Molecule& m,const Eigen::VectorXd& massesU) {
    if(m.atoms.size()!=3 || m.atoms[0].Z!=8 || m.atoms[1].Z!=6 || m.atoms[2].Z!=8 ||
       m.ElectronsNumber()!=22 || m.alphaElectrons!=m.betaElectrons ||
       m.ElectricField.X!=0. || m.ElectricField.Y!=0. || m.ElectricField.Z!=0.) return false;
    if(massesU.size()) {
        // Allow isotope masses rounded to three decimal places.
        if(massesU.size()!=3 || !massesU.allFinite() || massesU[0]!=massesU[2] ||
           std::abs(massesU[0]-15.99491461957)>1.e-3 ||
           (std::abs(massesU[1]-12.)>1.e-3 && std::abs(massesU[1]-13.00335483507)>1.e-3)) return false;
    }
    const auto x=CoordinatesBohr(m);
    const double r=.5*(x.tail<3>()-x.head<3>()).norm();
    return r>0. && std::isfinite(r) && (.5*(x.head<3>()+x.tail<3>())-x.segment<3>(3)).norm()<=1.e-4*r;
}

bool SupportsNaturalCO2(const Systems::Molecule& m,const Eigen::VectorXd& massesU) {
    return SupportsCO2Rotation(m,massesU) &&
           (!massesU.size() || massesU.isApprox(IsotopeMasses(m),1.e-10));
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
    const std::function<void(const OptimizationStep&)>& optimizationProgress,const PropertyProgress& progress)
{
    check(cancel);
    if(j.jobs<0) throw std::invalid_argument("Choose a nonnegative worker count. Zero is automatic.");
    auto s=j.surface;
    s.jobs=j.jobs;
    if(progress) s.progress=progress;
    PropertyResult result;
    result.job=j;
    result.job.surface.progress={};
    const auto x=CoordinatesBohr(s.molecule);
    result.geometry=MoleculeAt(s,x);
    if(j.massesU.size() && (j.massesU.size()!=x.size()/3 || !j.massesU.allFinite() ||
        j.massesU.minCoeff()<=0.))
        throw std::invalid_argument("Provide one positive isotope mass per atom.");
    CollisionMomentOptions moments;
    if(j.molecularCollisions) {
        if((j.task!=PropertyTask::Infrared && j.task!=PropertyTask::AnharmonicIR && j.task!=PropertyTask::RadialIR)
           || !s.restricted || s.method==PostHFMethod::CIS ||
           s.quantity!=CIScanQuantity::GroundTotal || s.scalarCorrection || result.geometry.atoms.size()<2)
            throw std::invalid_argument("Molecular collisions require restricted ground-state IR without scalar corrections.");
        moments=momentOptions(j);
        ValidateCollisionMolecule(result.geometry,moments);
        if(!j.massesU.size()) IsotopeMasses(result.geometry);
        if(j.partnerXYZ.find_first_not_of(" \t\r\n")!=std::string::npos) {
            if(!j.partnerBasis) throw std::invalid_argument("Supply a basis for the balance gas.");
            std::istringstream input(j.partnerXYZ);
            try {
                result.partnerGeometry=ReadXYZ(input,*j.partnerBasis,GeometryUnit::Angstrom);
                result.partnerGeometry->spherical=result.geometry.spherical;
                ValidateCollisionMolecule(*result.partnerGeometry,moments);
                IsotopeMasses(*result.partnerGeometry);
            } catch(const std::invalid_argument& error) {
                throw std::invalid_argument(std::string("Balance gas: ")+error.what());
            } catch(const std::length_error& error) {
                throw std::length_error(std::string("Balance gas: ")+error.what());
            }
        }
    }
    // Both molecules have passed the same electronic and workspace checks
    // before any geometry optimization, optical grid or response is started.
    auto response=[&] {
        check(cancel);
        if(!j.molecularCollisions) return;
        auto absorber=result.geometry;
        if(result.co2Modes) {
            // The optical CC correction can move the minimum. The CO2
            // comparison computes moments at the original MP2 grid center.
            co2::CO2 center;
            center.radius=result.mp2RadiusBohr;
            absorber=MoleculeAt(s,center.position(0,0,0));
        }
        if(progress) progress("Calculating absorber collision parameters",0,0);
        result.molecularParameters=CalculateCollisionParameters(absorber,j.massesU,cancel,progress,moments);
        if(result.partnerGeometry) {
            if(progress) progress("Calculating balance gas collision parameters",0,0);
            result.partnerParameters=CalculateCollisionParameters(*result.partnerGeometry,{},cancel,progress,moments);
        }
        check(cancel);
    };
    if(j.waterGrid) {
        const auto& grid=*j.waterGrid;
        if(j.co2Grid || j.task!=PropertyTask::AnharmonicIR || s.method!=PostHFMethod::MP2 ||
           s.quantity!=CIScanQuantity::GroundTotal || !s.restricted || s.scalarCorrection ||
           !SupportsWaterRotation(result.geometry) || result.geometry.atoms[0].Z!=8)
            throw std::invalid_argument("The water grid requires closed-shell MP2 and bent neutral O-H-H "
                "in that order, equal bonds and no external field or scalar correction.");
        if((!grid.fieldPath.empty() && grid.correction) ||
           (grid.fieldPath.empty() && !grid.correctionPath.empty()))
            throw std::invalid_argument("Choose saved H2O fields or calculate both fields.");
        water::Grid base;
        std::optional<water::Grid> correction;
        if(!grid.fieldPath.empty()) {
            if(progress) progress("Reading saved H2O fields",0,0);
            auto load=[](const std::string& path,bool delta) {
                std::ifstream in(std::filesystem::path(std::u8string(path.begin(),path.end())));
                return water::load(in,delta);
            };
            base=load(grid.fieldPath,false);
            auto description=[](const water::Grid& g) {
                return " ("+g.basis+(g.extrapolated ? ", Richardson)   " : ", fine step)   ");
            };
            result.archiveDescription="Saved spherical MP2"+description(base)+grid.fieldPath+"\n";
            if(!grid.correctionPath.empty()) {
                correction=load(grid.correctionPath,true);
                result.archiveDescription+="Saved spherical CCSD(T) - MP2"+description(*correction)
                                          +grid.correctionPath+"\n";
            }
        } else {
            if(!s.molecule.spherical) throw std::invalid_argument("Choose spherical functions for the H2O grid.");
            // Same solver defaults and independent determinants as the CLI.
            SurfaceSpec mp;
            mp.method=PostHFMethod::MP2;
            mp.molecule=result.geometry;
            mp.jobs=s.jobs;
            mp.progress=s.progress;
            auto cc=mp;
            if(grid.correction) {
                if(!grid.correction->Supports(1,8))
                    throw std::invalid_argument("Choose a correction basis covering H and O.");
                std::istringstream input("3\nwater\nO 0 0 0\nH 1.4 1.1 0\nH -1.4 1.1 0\n");
                cc.molecule=ReadXYZ(input,*grid.correction,GeometryUnit::Bohr);
                cc.molecule.spherical=true;
                EOM::CheckWorkspace(10,2*int(cc.molecule.CountNumberOfContractedGaussians())-10,6144);
            }
            const water::Geometry start{.5*(x.segment<3>(3)-x.tail<3>()).norm(),
                (.5*(x.segment<3>(3)+x.tail<3>())-x.head<3>()).norm()};
            const auto optimum=water::optimize(mp,start,cancel);
            base=water::sample(mp,optimum,"selected basis",false,cancel);
            if(grid.correction) correction=water::sample(cc,optimum,grid.correctionName,true,cancel);
        }
        check(cancel);
        const auto model=water::assemble(s,base,correction ? &*correction : nullptr,j.massesU);
        result.geometry=MoleculeAt(s,model.geometry.coordinates());
        result.waterEnergy=model.energy;
        result.waterDipole=model.dipole;
        result.waterModes=model.modes;
        result.forceField=model.field;
        response();
        return result;
    }
    if(j.co2Grid) {
        const auto& grid=*j.co2Grid;
        if(j.task!=PropertyTask::AnharmonicIR || s.method!=PostHFMethod::MP2 ||
           s.quantity!=CIScanQuantity::GroundTotal || !s.restricted || s.scalarCorrection ||
           !SupportsNaturalCO2(result.geometry,j.massesU))
            throw std::invalid_argument("The symmetric grid requires ground-state RHF MP2 of neutral linear "
                "16O-12C-16O in that order, equal bonds, no external field or scalar correction.");
        if(grid.correction && !grid.correction->Supports(6,8))
            throw std::invalid_argument("The correction basis must include carbon and oxygen.");
        if((!grid.fieldPath.empty() && grid.correction) ||
           (grid.fieldPath.empty() && !grid.correctionPath.empty()))
            throw std::invalid_argument("Choose a saved MP2 field with optional saved correction, or calculate both.");
        co2::CO2 model;
        if(!grid.fieldPath.empty()) {
            if(progress) progress("Reading saved CO2 fields",0,grid.correctionPath.empty()?1:2);
            check(cancel);
            std::string kind;
            auto load=[&](const std::string& path,bool correction) {
                return co2::loadGrid(std::u8string(path.begin(),path.end()),correction,&kind);
            };
            const auto base=load(grid.fieldPath,false);
            if(progress) progress("Reading saved CO2 fields",1,grid.correctionPath.empty()?1:2);
            check(cancel);
            result.archiveDescription="Saved "+kind+" ("+base.basis+")   "+grid.fieldPath+"\n";
            result.mp2RadiusBohr=model.radius=base.radius;
            auto t=base.t;
            if(!grid.correctionPath.empty()) {
                const auto delta=load(grid.correctionPath,true);
                delta.requireConvention(base.spherical());
                result.archiveDescription+=std::string("Saved CCSD(T) - MP2 ")+
                    (kind=="CO2-delta-mu-v1"?"energy and dipole":"energy")+
                    " correction ("+delta.basis+")   "+grid.correctionPath+"\n";
                t=model.combine(t,delta.radius,delta.t);
                if(progress) progress("Reading saved CO2 fields",2,2);
            }
            check(cancel);
            result.forceField=model.field(t);
            result.co2Modes=model.m;
            result.geometry=MoleculeAt(s,model.position(0,0,0));
            response();
            return result;
        }
        // Use the same fresh, independent SCF solves as the full CO2 grid
        // driver. The general UI's guess and mixing defaults are different.
        std::optional<co2::CO2> correction;
        if(grid.correction) {
            const auto& delta=correction.emplace(*grid.correction,s.molecule.spherical);
            const int n=static_cast<int>(delta.s.molecule.CountNumberOfContractedGaussians());
            EOM::CheckWorkspace(22,2*n-22,co2::CO2::workspaceMiB);
        }
        model.s.molecule=s.molecule;
        model.s.method=PostHFMethod::MP2;
        model.s.maxIterations=240;
        model.radius=.5*(x.tail<3>()-x.head<3>()).norm();
        model.jobs=j.jobs;
        model.progress=s.progress;
        model.cancel=cancel;
        model.optimize(nullptr,false);
        result.mp2RadiusBohr=model.radius;
        auto t=model.extrapolatedGrid(3.);
        if(!(std::abs(t[22]/(2.*model.D(8,2)))<2.e-7))
            throw std::runtime_error("The symmetric MP2 grid is not stationary at the optimized C-O distance.");
        t[22]=0.; // optimized symmetric stretch, remove residual force noise
        if(correction) {
            check(cancel);
            auto& delta=*correction;
            delta.radius=model.radius;
            delta.jobs=j.jobs;
            delta.progress=s.progress;
            delta.probeStep=3.;
            delta.cancel=cancel;
            auto energy=delta.correction(false);
            const auto mu=delta.correction(true);
            for(int i:{7,16}) energy.segment<5>(i)=mu.segment<5>(i);
            t=model.combine(t,delta.radius,energy);
        }
        check(cancel);
        result.forceField=model.field(t);
        result.co2Modes=model.m;
        result.geometry=MoleculeAt(s,model.position(0,0,0));
        response();
        return result;
    }
    OptimizationOptions opt;
    opt.gradient=j.derivatives.gradient;
    opt.differenceStep=j.derivatives.step;
    opt.extrapolate=j.derivatives.extrapolate;
    opt.progress=optimizationProgress;
    if(j.preconditionerBasis) opt.preconditionerBasis=&*j.preconditionerBasis;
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
        if(j.molecularCollisions) {
            Eigen::Index i;
            result.curve->lowerHartree.minCoeff(&i);
            if(!i || i==j.radiiBohr.size()-1)
                throw std::invalid_argument("Extend the radial scan to bracket the collision geometry minimum.");
            Eigen::VectorXd point=x;
            point.tail<3>()=x.head<3>()+j.radiiBohr[i]*(x.tail<3>()-x.head<3>()).normalized();
            result.geometry=MoleculeAt(s,point);
        }
        break;
    }
    default: throw std::invalid_argument("Unknown property calculation");
    }
    response();
    return result;
}

PropertyOutput PresentProperties(const PropertyResult& result,const PropertyDisplay& requested,Stop cancel,
                                 const PropertyProgress& progress) {
    check(cancel);
    if(requested.jobs<0) throw std::invalid_argument("Choose a nonnegative worker count. Zero is automatic.");
    if(progress) progress("Preparing property report",0,0);
    check(cancel);
    auto display=requested;
    if(display.infrared.enabled) {
        const auto& cell=display.infrared;
        ValidateInfraredOptions(cell);
        const bool anharmonic=result.job.task==PropertyTask::AnharmonicIR;
        if(!anharmonic && result.job.task!=PropertyTask::Infrared && result.job.task!=PropertyTask::RadialIR)
            throw std::invalid_argument("Gas cell spectra require harmonic, anharmonic or radial infrared intensities.");
        if(cell.molecularWidths) {
            const auto method=momentOptions(result.job).method;
            if(!result.job.molecularCollisions || !result.molecularParameters ||
               !(cell.moments==result.job.moments) || result.molecularParameters->momentMethod!=method ||
               (result.partnerParameters && result.partnerParameters->momentMethod!=method) ||
               result.job.partnerXYZ!=cell.partnerXYZ ||
               (cell.moleFraction<1. && (!result.partnerGeometry || !result.partnerParameters)))
                throw std::invalid_argument("Run Calculate with the selected collision moments, basis and partner before replotting.");
            if(cell.naturalCO2 && !result.co2Modes)
                throw std::invalid_argument("Molecular widths for natural CO2 require a symmetric CO2 grid result.");
            if(cell.molecularStateWidths && result.job.task!=PropertyTask::RadialIR) {
                auto model=display.rotor;
                model.maxLowerJ.reset();
                if(!display.resolveRotation || model.custom() ||
                   (anharmonic && display.anharmonic.method!=AnharmonicMethod::VCI))
                    throw std::invalid_argument("Resolve rotation with the calculated rigid rotor for molecular state widths. "
                                                "For anharmonic IR select all-mode VCI.");
            }
        }
        if(cell.naturalCO2 && (!anharmonic || !display.resolveRotation ||
           display.anharmonic.method!=AnharmonicMethod::VCI ||
           !SupportsNaturalCO2(result.geometry,result.job.massesU)))
            throw std::invalid_argument("For natural CO2 use all four modes of 16O-12C-16O and resolve VCI rotation.");
        if(cell.co2SelfWidth && !SupportsCO2Rotation(result.geometry))
            throw std::invalid_argument("The self-capture width is specific to neutral symmetric O-C-O.");
        if((cell.waterSelfWidth || cell.waterStateWidths) && !SupportsWaterRotation(result.geometry,result.job.massesU))
            throw std::invalid_argument("Calculated water widths require symmetric H2-16O.");
        if(cell.waterStateWidths && (!anharmonic || !result.waterModes || !result.job.waterGrid ||
           !display.resolveRotation || display.anharmonic.method!=AnharmonicMethod::VCI))
            throw std::invalid_argument("State-dependent H2O widths require a water grid result and VCI rotation.");
        if(cell.co2StateWidths && (!anharmonic || !display.resolveRotation ||
           display.anharmonic.method!=AnharmonicMethod::VCI))
            throw std::invalid_argument("J-dependent CO2 broadening requires VCI and Resolve rotation.");
        display.temperatureK=cell.temperatureK;
        display.absoluteIR=true;
        display.unit=Spectral::SpectrumUnit::InverseCentimeter;
    }
    if(!(display.temperatureK>=0. && std::isfinite(display.temperatureK) &&
         display.irNoiseFloor>=0. && std::isfinite(display.irNoiseFloor)))
        throw std::invalid_argument("Use a nonnegative finite temperature and IR noise floor.");
    const auto& job=result.job;
    const auto& spec=job.surface;
    PropertyOutput out;
    std::vector<InfraredLine> mixture;
    std::vector<RotationalLine> resolved;
    bool darkIR=false;
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text<<std::setprecision(12);
    const auto& m=result.geometry;
    if(job.task==PropertyTask::AnharmonicIR) {
        if(!result.forceField || (result.waterModes ? !job.waterGrid : result.co2Modes ? !job.co2Grid :
            (!result.derivatives || !result.derivatives->hessian.size())))
            throw std::invalid_argument("Missing anharmonic force field or equilibrium derivatives.");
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
    text<<(spec.restricted?"RHF":"UHF")<<"   "<<m.alphaElectrons<<" alpha, "<<m.betaElectrons<<" beta   ";
    if(result.archiveDescription.empty())
        text<<m.CountNumberOfContractedGaussians()<<" AOs   "<<(m.spherical?"real spherical":"Cartesian")<<" basis\n";
    else text<<(job.molecularCollisions ? "Archived optical fields. Basis selectors apply to collisions.\n" :
                 "Using archived fields. Electronic basis selectors are inactive for this calculation.\n")
             <<result.archiveDescription;
    if(display.infrared.enabled && display.infrared.molecularWidths) momentReport(text,result);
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
    if(result.waterModes) {
        const auto x=CoordinatesBohr(m);
        const water::Geometry g{x[3],x[4]};
        text<<"H2O symmetric grid, spherical MP2, relaxed dipoles";
        const auto& grid=*job.waterGrid;
        if(grid.correction || !grid.correctionPath.empty()) {
            text<<" + CCSD(T) - MP2";
            if(grid.correction) text<<" in "<<grid.correctionName;
            text<<", central field step 0.0005 au";
        }
        if(grid.fieldPath.empty()) text<<"\nRichardson extrapolation with doubled steps.";
        text<<"\nFine displacement 0.015 bohr, 0.030 for orders 5 and 6."
            <<"\nEquilibrium O-H "<<g.bond()<<" angstrom   H-O-H "<<g.angle()<<" degrees"
            <<"\nTotal energy "<<result.waterEnergy<<" hartree   dipole "<<std::abs(result.waterDipole)*DebyePerAtomicUnit<<" D"
            <<"\nHarmonic frequencies (cm^-1) "<<result.waterModes->frequenciesCm.transpose()
            <<"\nQuanta follow increasing harmonic frequency (v2, v1, v3 in the H2O preset).\n";
        darkIR=anharmonicReport(out,text,result,*result.waterModes,display,cancel,mixture,resolved,display.jobs,progress);
    }
    if(result.co2Modes) {
        const auto x=CoordinatesBohr(m);
        text<<"Symmetric O-C-O grid, molecule aligned with z.\n";
        if(result.archiveDescription.empty())
            text<<"Relaxed MP2 dipoles. Richardson extrapolation in mass-weighted coordinates, steps 6 and 3 au.\n";
        text<<"MP2 C-O distance "<<result.mp2RadiusBohr*Bohr<<" angstrom\n";
        if(job.co2Grid->correction)
            text<<"CCSD(T) - MP2 energy and dipole correction in "<<job.co2Grid->correctionName
                <<", central field step "<<co2::CO2::fieldStep<<" au.\n";
        if(job.co2Grid->correction || !job.co2Grid->correctionPath.empty())
            text<<"Composite C-O distance "<<.5*(x.tail<3>()-x.head<3>()).norm()*Bohr<<" angstrom\n";
        text<<"Harmonic frequencies (cm^-1) "<<result.co2Modes->frequenciesCm.transpose()<<'\n';
        darkIR=anharmonicReport(out,text,result,*result.co2Modes,display,cancel,mixture,resolved,display.jobs,progress);
    }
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
            auto modes=AnalyzeVibrations(m,r.hessian,r.dipoleJacobian,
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
                darkIR=anharmonicReport(out,text,result,modes,display,cancel,mixture,resolved,display.jobs,progress);
            else if(modes.frequenciesCm.size() && r.dipoleJacobian.size() && stationary &&
                !modes.imaginary && !modes.marginal && !modes.borderlineLinear) {
                out.ordinate=display.absoluteIR ? "IR intensity (km/mol)" : "IR intensity (relative)";
                // Decide on whole fundamentals before splitting them. A weak
                // rotational component of a bright band must survive.
                darkIR=modes.intensities.size() && modes.intensities.maxCoeff()<=display.irNoiseFloor;
                if(display.resolveRotation) {
                    out.generalRotor=true;
                    rotorReport(text,spec,display,&modes);
                    if(const auto mu=opticalDipole(result,modes,display,text))
                        modes.hermanWallis=HarmonicHermanWallis(modes,CoordinatesBohr(m),*mu);
                    text<<"Line frequency and stimulated emission redistribute each harmonic band intensity.\n";
                    const bool linear=modes.rotor==Rotor::Linear;
                    const bool axial=display.rotor.usesCoriolis(modes.frequenciesCm.size());
                    text<<"Mode   branch   lower J,sublevel   upper J,sublevel   cm^-1   "
                        <<(display.absoluteIR ? "IR intensity (km/mol)" : "relative intensity")<<"   lower parity";
                    if(linear) text<<"   upper bend parity";
                    if(axial) text<<"   lower K   upper K";
                    text<<'\n';
                    auto bands=RotationalBands(modes,display.temperatureK,cancel,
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
                    if(display.infrared.enabled && display.infrared.molecularStateWidths)
                        resolved=std::move(bands);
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
            out.ordinate=display.absoluteIR ? "Radial IR (km/mol)" : "Radial IR (relative)";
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
            if(display.absoluteIR) text<<"Cutoff diagnostics use relative weights. Line intensities use km/mol.\n";
            out.radialCutoffWarning=radialConvergence(text,diagnostics);
            darkIR=std::all_of(transitions.begin(),transitions.end(),[&](const auto& t){
                return t.weight>=0. && t.weight<=display.irNoiseFloor;
            });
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
        const bool absoluteRadial=job.task==PropertyTask::RadialIR && display.absoluteIR;
        if(absoluteRadial) text<<" (km/mol)";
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
            // RadialInfrared includes 2 E |mu|^2, rotational branching,
            // normalized populations and stimulated emission, as for VCI.
            const double weight=t.weight*(absoluteRadial ? IRKmPerMolFactor : 1.);
            out.lines.push_back({useFit ? fit/Spectral::wavenumberPerHartree : t.energyHartree,weight});
            if(display.infrared.enabled && display.infrared.molecularStateWidths) {
                // Use a common radial transition phase within a given
                // v,v',branch. It cancels in every transfer rectangle.
                RotationalLine line{t.lowerV*maxRadialLevels+t.upperV,t.lowerJ,t.upperJ,0,0,
                                    useFit ? fit : dvr,weight};
                line.opticalAmplitude=1.;
                resolved.push_back(line);
            }
            text<<t.lowerV<<','<<t.lowerJ<<"   "<<t.upperV<<','<<t.upperJ<<"   "
                <<(useFit ? fit : dvr)<<"   "<<t.dipoleStrength<<"   "<<weight;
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
    if(display.infrared.enabled && !out.lines.empty() && !darkIR) {
        gasCell(out,text,result,display,mixture,resolved,cancel,display.jobs,progress);
    } else if (!out.lines.empty()) {
        const double grouping=display.groupingCm ? *display.groupingCm/Spectral::wavenumberPerHartree :
            (result.soc || result.phosphorescence ? job.soc.degeneracyHartree : 0.);
        const bool sticks=display.profile==Spectral::ElectronicSpectrum::LineShape::Stick;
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
