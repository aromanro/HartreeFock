#include "Phosphorescence.h"
#include "RelativityDetail.h"
#include "ChemUtils.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <stdexcept>

namespace HartreeFock {
    namespace {
        using Stop = const std::atomic_bool*;
        using Eigen::VectorXd;

        void check(Stop cancel)
        {
            if (cancel && *cancel) throw std::runtime_error("Phosphorescence calculation cancelled.");
        }

        NormalModes minimumModes(const char* surface,const Systems::Molecule& m,const Eigen::MatrixXd& hessian,
            const VectorXd& masses)
        {
            auto modes=AnalyzeVibrations(m,hessian,{},masses);
            if (!modes.frequenciesCm.size() || modes.imaginary || modes.marginal || modes.borderlineLinear)
                throw std::runtime_error(std::string(surface)+" must be a minimum with resolved, positive vibrational frequencies.");
            return modes;
        }

        struct Group {
            int begin,end; // half-open, in mixed energy order
            bool emitter;
        };

        // A degenerate eigensolver may rotate eigenvectors arbitrarily.
        // Compare the trace of the parent projector over each entire group.
        // Accept an isolated S0 and exactly three majority-T1 components.
        std::vector<Group> assign(const PhosphorescenceResult& r)
        {
            const auto& soc=r.soc;
            const auto& w=soc.parentWeights;
            const auto n=soc.totalHartree.size();
            if (n<4 || w.cols()!=n || !w.allFinite() || !soc.totalHartree.allFinite() ||
                r.singletParent<0 || r.singletParent>=w.rows() ||
                r.tripletParent<0 || r.tripletParent>=w.rows() || r.tripletParent==r.singletParent ||
                !(soc.degeneracyHartree>=0.) || !std::isfinite(soc.degeneracyHartree))
                throw std::invalid_argument("Invalid phosphorescence parent mapping.");
            std::vector<Group> groups;
            int emitters=0;
            for (int first=0;first<n;) {
                int last=first+1;
                while (last<n && soc.excitationEnergy(last)-soc.excitationEnergy(last-1)
                    <=soc.degeneracyHartree) ++last;
                if (!first && (last!=1 || w(r.singletParent,0)<=.500001))
                    throw std::runtime_error("The mixed S0 ground level is ambiguous.");
                const double weight=w.row(r.tripletParent).segment(first,last-first).mean();
                if (std::abs(weight-.5)<=1.e-6)
                    throw std::runtime_error("Ambiguous triplet character in a mixed level group.");
                const bool emitter=weight>.5;
                if (emitter) emitters+=last-first;
                groups.push_back({first,last,emitter});
                first=last;
            }
            if (emitters!=3 || groups.front().emitter)
                throw std::runtime_error("Cannot uniquely assign three T1-like mixed levels. Check the SOC parent window.");
            return groups;
        }

        std::vector<double> populations(const std::vector<Group>& groups,const std::vector<double>& input)
        {
            const auto n=static_cast<std::size_t>(groups.back().end);
            std::vector<double> values(n);
            if (input.empty()) {
                for (const auto& g:groups) if (g.emitter)
                    std::fill(values.begin()+g.begin,values.begin()+g.end,1./3.);
                return values;
            }
            if (input.size()!=n)
                throw std::invalid_argument("Specify one population per mixed sublevel.");
            double largest=0.;
            for (double p:input) {
                if (!(p>=0.) || !std::isfinite(p)) throw std::invalid_argument("Invalid mixed-state population.");
                largest=(std::max)(largest,p);
            }
            if (!largest) throw std::invalid_argument("At least one population must be positive.");
            for (std::size_t i=0;i<n;++i) values[i]=input[i]/largest;
            const double sum=std::accumulate(values.begin(),values.end(),0.);
            for (const auto& g:groups) {
                auto first=values.begin()+g.begin,last=values.begin()+g.end;
                const double mean=std::accumulate(first,last,0.)/sum/(g.end-g.begin);
                std::fill(first,last,mean);
            }
            return values;
        }

        void describeMinimum(std::ostream& text,const char* name,const OptimizationResult& opt,
            const NormalModes& modes,const Eigen::MatrixXd& hessian)
        {
            text<<name<<" spin-free minimum (hartree) "<<opt.point.totalHartree
                <<"  <S^2> "<<opt.point.lowerSpinSquared
                <<"  accepted steps "<<(opt.history.empty()?0:opt.history.size()-1)
                <<"  rejected "<<opt.rejectedSteps<<"  evaluations "<<opt.evaluations
                <<"\nFrequencies (cm^-1) "<<modes.frequenciesCm.transpose()
                <<"\nZero-point energy (hartree) "<<modes.zpeHartree
                <<"\nCartesian Hessian (hartree/bohr^2)\n"<<hessian<<'\n';
        }
    }

    PhosphorescenceResult CalculatePhosphorescence(const SurfaceSpec& s,const OptimizationOptions& opt,
        int parents,const SpinOrbitOptions& options,bool vibronic,const VectorXd& massesU,Stop cancel)
    {
        check(cancel);
        if ((s.method!=PostHFMethod::FCI && s.method!=PostHFMethod::CASCI) ||
            s.scalarCorrection || CorrectCAS(*s.method,s.ci) ||
            s.molecule.alphaElectrons!=s.molecule.betaElectrons || s.molecule.atoms.size()<2)
            throw std::invalid_argument("Phosphorescence requires molecular FCI or CASCI with equal alpha and beta counts and no energy corrections.");
        if (opt.gradient!=DerivativeMethod::Numerical)
            throw std::invalid_argument("Triplet relaxation requires numerical derivatives.");
        if (parents==1)
            throw std::invalid_argument("Include both S0 and T1. Select at least two SOC parents or zero for all.");
        auto triplet=s;
        triplet.molecule=MoleculeAt(s,CoordinatesBohr(s.molecule));
        triplet.ci.twiceSpin=2;
        triplet.quantity=CIScanQuantity::GroundTotal;
        triplet.seedFromAnchor=true;
        const auto& molecule=triplet.molecule;
        const int orbitals=molecule.CountNumberOfContractedGaussians();
        const int electrons=molecule.alphaElectrons;
        PreviewCI(*s.method,triplet.ci,orbitals,electrons,electrons);
        auto all=s.ci;
        all.twiceSpin=CISettings::allSpins;
        const auto size=PreviewCI(*s.method,all,orbitals,electrons,electrons);
        RelativityDetail::preflightSpinOrbitCI(orbitals,size,parents,options);
        SpinOrbitIntegrals charges;
        RelativityDetail::selectCharges(molecule,options,charges);
        PhosphorescenceResult out;
        out.massesU=massesU.size() ? massesU : IsotopeMasses(molecule);
        if (out.massesU.size()!=static_cast<Eigen::Index>(molecule.atoms.size()) ||
            !out.massesU.allFinite() || out.massesU.minCoeff()<=0.)
            throw std::invalid_argument("Provide a positive mass for each atom.");
        DerivativeRequest h;
        h.gradient=DerivativeMethod::None;
        h.hessian=DerivativeMethod::Numerical;
        h.step=opt.differenceStep;
        h.extrapolate=opt.extrapolate;
        ValidateDerivativeRequest(triplet,h);
        out.triplet=OptimizeGeometry(triplet,opt,cancel);
        if (!out.triplet.converged)
            throw std::runtime_error("T1 relaxation failed. "+out.triplet.diagnostic);
        const auto& t=out.triplet.point;
        out.tripletGeometry=MoleculeAt(triplet,t);
        out.tripletHessian=Differentiate(triplet,t,h,cancel).hessian;
        const auto upper=minimumModes("T1",out.tripletGeometry,out.tripletHessian,out.massesU);

        // Match both spin-free parents before the all-spin vectors leave
        // scope. The energy-ordered root number alone is not a state ID.
        auto lowerAtTriplet=RelativityDetail::singletAtTriplet(t,[&](HartreeFockAlgorithm& hf,
                const CIResult& previous,const CIResult& lower) {
            RelativityDetail::TripletMatch match{previous,lower};
            out.soc=RelativityDetail::spinOrbitCI(hf,*s.method,all,parents,options,&match);
            out.tripletParent=match.parent;
            out.singletParent=0;
            out.tripletOverlap=match.tripletOverlap;
            out.singletOverlap=match.singletOverlap;
        },cancel);
        out.spinFreeVertical=t.totalHartree-lowerAtTriplet.totalHartree;
        assign(out);
        if (vibronic) {
            auto singlet=triplet;
            singlet.ci.twiceSpin=0;
            singlet.molecule=out.tripletGeometry;
            out.singlet=OptimizeGeometry(singlet,opt,cancel,&lowerAtTriplet);
            if (!out.singlet->converged)
                throw std::runtime_error("S0 relaxation failed. "+out.singlet->diagnostic);
            const auto& g=out.singlet->point;
            out.singletGeometry=MoleculeAt(singlet,g);
            out.singletHessian=Differentiate(singlet,g,h,cancel).hessian;
            const auto lower=minimumModes("S0",out.singletGeometry,out.singletHessian,out.massesU);
            if (lower.frequenciesCm.size()!=upper.frequenciesCm.size())
                throw std::runtime_error("Duschinsky phosphorescence requires the same number of modes at both minima. Use vertical phosphorescence for a change in linearity.");
        }
        check(cancel);
        return out;
    }

    PhosphorescenceSpectrum PhosphorescenceLines(const PhosphorescenceResult& r,int maxQuanta,
        bool power,const std::vector<double>& input,const VectorXd& massesU,Stop cancel)
    {
        check(cancel);
        PhosphorescenceSpectrum result;
        const auto& soc=r.soc;
        const auto groups=assign(r);
        result.populations=populations(groups,input);
        const auto& masses=massesU.size()?massesU:r.massesU;
        const auto upper=minimumModes("T1",r.tripletGeometry,r.tripletHessian,masses);
        std::ostringstream text;
        text.imbue(std::locale::classic());
        text<<std::setprecision(12)
            <<(r.singlet?"Vibronic":"Vertical")<<" phosphorescence T1 -> S0 at the spin-free triplet minimum\n"
            <<"One-electron Breit-Pauli SOC at T1 only. No SOC forces. "<<soc.chargeSource<<"\nCharges";
        for (double z:soc.charges) text<<' '<<z;
        text<<"\nIsotope masses (u) "<<masses.transpose()<<'\n';
        describeMinimum(text,"T1",r.triplet,upper,r.tripletHessian);
        text<<"S0 parent "<<r.singletParent<<"  overlap "<<r.singletOverlap
            <<"    T1 parent "<<r.tripletParent<<"  overlap "<<r.tripletOverlap
            <<"\nSpin-free vertical gap (hartree) "<<r.spinFreeVertical
            <<"\nHermiticity residual "<<soc.hermiticityResidual<<"  eigenpair residual "<<soc.eigenpairResidual
            <<"\nParent  2S  hartree\n";
        for (const auto& p:soc.parents.components) if (p.twiceProjection==0)
            text<<p.parent<<"  "<<p.twiceSpin<<"  "<<p.totalHartree<<'\n';
        text<<(input.empty()?"Equal populations of the three T1-like levels.":"Normalized input populations, averaged within unresolved groups.")
            <<"\nMixed level  hartree  S0 weight  T1 weight  population  emitter\n";
        std::vector<bool> emitter(result.populations.size());
        for (const auto& g:groups) for (int i=g.begin;i<g.end;++i) {
            emitter[i]=g.emitter;
            text<<i<<"  "<<soc.totalHartree[i]<<"  "<<soc.parentWeights(r.singletParent,i)
                <<"  "<<soc.parentWeights(r.tripletParent,i)<<"  "<<result.populations[i]
                <<(g.emitter?"  yes\n":"  no\n");
        }

        double origin=0.;
        std::optional<FranckCondonTable> fc;
        if (r.singlet) {
            const auto lower=minimumModes("S0",r.singletGeometry,r.singletHessian,masses);
            describeMinimum(text,"S0",*r.singlet,lower,r.singletHessian);
            text<<"S0 geometry (bohr)\n";
            for (const auto& a:r.singletGeometry.atoms)
                text<<Chemistry::ChemUtils::GetAtomNameForZ(a.Z)<<' '<<a.position.X<<' '
                    <<a.position.Y<<' '<<a.position.Z<<'\n';
            const auto transform=AlignVibrations(r.singletGeometry,lower,r.tripletGeometry,upper);
            fc=FranckCondonFactors(transform,maxQuanta,0,cancel);
            result.retainedProbability=fc->factors.col(0).sum();
            const double adiabatic=r.triplet.point.totalHartree-r.singlet->point.totalHartree;
            origin=adiabatic+upper.zpeHartree-lower.zpeHartree;
            text<<"Spin-free adiabatic gap "<<adiabatic<<"  0-0 "<<origin<<" hartree\n"
                <<"Each 0-0 origin adds the mixed minus spin-free vertical gap at T1.\n"
                <<"Condon transition dipoles at T1. Duschinsky, upper v'=0, total lower quanta <= "
                <<maxQuanta<<"  states "<<fc->factors.rows()<<"\nFranck-Condon retained probability before energy filtering "
                <<result.retainedProbability<<'\n';
            if (result.retainedProbability<.99)
                text<<"Warning: low Franck-Condon coverage. Increase the total quantum cutoff.\n";
        }
        text<<"Upper -> lower   mixed cm^-1   strength (au)   vertical A (1/s)   population\n";
        int channels=0;
        double photons=0.,radiated=0.;
        for (const auto& line:soc.lines) {
            check(cancel);
            if (line.lowerState!=0 || !emitter.at(line.upperState)) continue;
            ++channels;
            const double p=result.populations[line.upperState],strength=line.getDipoleStrength();
            text<<line.upperState<<" -> 0  "<<line.energy*Spectral::wavenumberPerHartree
                <<"  "<<strength<<"  "<<line.getEinsteinA()<<"  "<<p<<'\n';
            auto append=[&](double energy,double rate) {
                check(cancel);
                photons+=rate;
                radiated+=rate*energy;
                result.lines.push_back({energy,power?rate*energy:rate});
            };
            if (fc) {
                // Use the mixed dipole strength, never a pre-weighted
                // vertical A. Each vibronic line has its own energy cubed.
                const double shifted=origin+(line.energy-r.spinFreeVertical);
                text<<"Mixed 0-0 (hartree) "<<shifted<<'\n';
                for (const auto& band:DuschinskyEmission(*fc,shifted,strength,false))
                    append(band.energyHartree,p*band.weight);
            } else append(line.energy,p*line.getEinsteinA());
        }
        if (channels!=3 || !std::isfinite(photons+radiated))
            throw std::runtime_error("Missing or invalid T1 to S0 channel.");
        text<<"T1 -> S0 totals after energy filtering   photons/s "<<photons
            <<"   radiated power (hartree/s) "<<radiated<<'\n';
        result.total=power?radiated:photons;
        result.report=text.str();
        return result;
    }
}
