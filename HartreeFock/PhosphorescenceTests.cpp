#include "PropertyJob.h"
#include "Phosphorescence.h"
#include "RelativityDetail.h"
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>

namespace {
    using namespace HartreeFock;

    void require(bool condition,const char* diagnostic)
    {
        if (!condition) throw std::runtime_error(diagnostic);
    }

    template<class F> void reject(F attempt,const char* diagnostic)
    {
        try {attempt();}
        catch (const std::invalid_argument&) {return;}
        catch (const std::runtime_error&) {return;}
        throw std::runtime_error(diagnostic);
    }

    double sum(const PropertyOutput& out)
    {
        double result=0.;
        for (const auto& line:out.lines) result+=line.weight;
        return result;
    }

    PropertyJob boron(const Chemistry::Basis& basis)
    {
        PropertyJob j;
        j.task=PropertyTask::Phosphorescence;
        std::istringstream input("3\nBH2+\nB 0 0 0\nH 0 2 -1.3\nH 0 -2 -1.3\n");
        j.surface.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr,3,3);
        j.surface.method=PostHFMethod::CASCI;
        j.surface.ci.inactive={0};
        j.surface.ci.active={1,2,3,4,5,6};
        j.parents=8;
        j.derivatives.gradient=DerivativeMethod::Numerical;
        return j;
    }

    double fixedGeometry(PropertyJob job,const Systems::Molecule& m,bool off)
    {
        job.task=PropertyTask::SpinOrbit;
        job.surface.molecule=m;
        if (off) {
            job.soc.charge=SpinOrbitCharge::Effective;
            job.soc.effectiveZ={{1,0.},{5,0.}};
            job.soc.source="Zero-coupling control";
        }
        const auto data=CalculateProperties(job);
        const auto& soc=data.soc.value();
        require(soc.parentWeights.rows()==8 && soc.parentWeights(0,0)>.999 &&
            soc.parentWeights.row(1).segment(1,3).minCoeff()>.999,
            "Expected a singlet and three T1-like BH2+ components.");
        require(soc.populations[0]==1.,"Fixed-geometry SOC should still populate only S0 by default.");
        PropertyDisplay d;
        d.observable=Observation::Photons;
        d.populations.assign(soc.totalHartree.size(),0.);
        d.populations[1]=d.populations[2]=d.populations[3]=1.;
        const auto plot=PresentProperties(data,d);
        double rate=0.;
        for (std::size_t i=0;i<soc.lines.size();++i)
            if (soc.lines[i].lowerState==0) rate+=plot.lines[i].weight;
        return rate;
    }

    void preflight(const PropertyJob& job)
    {
        bool started=false;
        auto attempt=[&](PropertyJob bad) {
            reject([&]{CalculateProperties(bad,nullptr,[&](const OptimizationStep&){started=true;});},
                "Accepted an unsupported phosphorescence job.");
        };
        auto bad=job;
        bad.parents=1;
        attempt(bad);
        bad=job;
        bad.surface.method=PostHFMethod::CASSCF;
        attempt(bad);
        bad=job;
        bad.surface.ci.correction=MRPT2Method::StronglyContractedNEVPT2;
        attempt(bad);
        bad=job;
        bad.surface.scalarCorrection=true;
        attempt(bad);
        bad=job;
        bad.soc.charge=SpinOrbitCharge::Effective;
        attempt(bad);
        bad=job;
        bad.surface.restricted=false;
        bad.surface.molecule.alphaElectrons=4;
        bad.surface.molecule.betaElectrons=2;
        attempt(bad);
        require(!started,"Invalid phosphorescence job started geometry optimization.");
    }

    void invariance(PhosphorescenceResult r,double rate)
    {
        // Change the parent labels and all operator phases together.
        // Neither the sorted mixed eigenvectors nor their phases are fixed.
        auto states=r.soc.parents;
        for (std::size_t i=0;i<states.components.size();++i) {
            auto& c=states.components[i];
            if (c.parent==r.singletParent) c.parent=r.tripletParent;
            else if (c.parent==r.tripletParent) c.parent=r.singletParent;
            if (i%2) {
                for (auto* a:{&states.spinOrbit,&states.dipoles[0],&states.dipoles[1],&states.dipoles[2]}) {
                    a->row(i)*=-1.;
                    a->col(i)*=-1.;
                }
            }
        }
        std::swap(r.tripletParent,r.singletParent);
        r.soc=InteractSpinStates(std::move(states));
        require(std::abs(PhosphorescenceLines(r,0,false).total-rate)<1.e-9,
            "Parent labels or phase affected the phosphorescence rate.");
        const double originalTolerance=r.soc.degeneracyHartree;
        r.soc.degeneracyHartree=1.e-6; // combine all three T1-like sublevels
        std::vector<double> unresolved(r.soc.totalHartree.size(),0.);
        unresolved[1]=1.;
        const auto averaged=PhosphorescenceLines(r,0,false,unresolved);
        require(std::abs(averaged.total-rate)<1.e-9 && averaged.populations[3]==1./3.,
            "The unresolved triplet did not share its population equally.");
        r.soc.degeneracyHartree=originalTolerance;
        r.soc.parentWeights(r.tripletParent,1)=.5;
        reject([&]{PhosphorescenceLines(r,0,false);},"Ambiguous T1 mapping accepted.");
        r.singletParent=-1;
        reject([&]{PhosphorescenceLines(r,0,false);},"Missing S0 mapping accepted.");
    }

    void fullCIParents(const Chemistry::Basis& basis)
    {
        // H2 has a repulsive triplet. Exercise just the same-geometry FCI
        // handoff, including all spin components, without assuming a minimum.
        SurfaceSpec s;
        std::istringstream input("2\nH2\nH 0 0 0\nH 0 0 1.4\n");
        s.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr,1,1);
        s.method=PostHFMethod::FCI;
        s.ci.twiceSpin=2;
        s.quantity=CIScanQuantity::GroundTotal;
        const auto upper=EvaluateSurface(s,CoordinatesBohr(s.molecule));
        bool matched=false;
        const auto lower=RelativityDetail::singletAtTriplet(upper,
            [&](HartreeFockAlgorithm& hf,const CIResult& triplet,const CIResult& singlet) {
                RelativityDetail::TripletMatch match{triplet,singlet};
                const auto soc=RelativityDetail::spinOrbitCI(hf,*s.method,s.ci,0,{},&match);
                matched=match.parent>0 && match.singletOverlap>.999999 && match.tripletOverlap>.999999 &&
                    soc.parentWeights.rows()==4 && soc.totalHartree.size()==6;
            },nullptr);
        require(matched && upper.totalHartree>lower.totalHartree,"FCI singlet and triplet parent mapping.");
    }

    void silylene(const Chemistry::Basis& basis)
    {
        PropertyJob j;
        j.task=PropertyTask::VibronicPhosphorescence;
        std::istringstream input("3\nSiH2\nSi 0 0 0\nH 0 2.45 -1.42\nH 0 -2.45 -1.42\n");
        j.surface.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr,8,8);
        j.surface.method=PostHFMethod::CASCI;
        j.surface.ci.inactive={0,1,2,3,4,5};
        j.surface.ci.active={6,7,8,9,10};
        j.surface.maxIterations=150;
        j.parents=8;
        auto data=CalculateProperties(j);
        const auto& r=data.phosphorescence.value();
        require(r.singlet && r.singlet->converged && r.triplet.converged &&
            r.singletOverlap>.999999 && r.tripletOverlap>.999999 &&
            std::abs(r.triplet.point.totalHartree+286.653344056)<1.e-6 &&
            std::abs(r.singlet->point.totalHartree+286.698663062)<1.e-6 &&
            std::abs(r.spinFreeVertical-.02274003728)<1.e-5,
            "SiH2 spin-free minima, parent identification or vertical gap.");
        const auto t=AnalyzeVibrations(r.tripletGeometry,r.tripletHessian);
        const auto s=AnalyzeVibrations(r.singletGeometry,r.singletHessian);
        const double origin=r.triplet.point.totalHartree-r.singlet->point.totalHartree+
            t.zpeHartree-s.zpeHartree;
        require(t.frequenciesCm.size()==3 && s.frequenciesCm.size()==3 &&
            t.frequenciesCm.minCoeff()>1100. && s.frequenciesCm.minCoeff()>1300. &&
            std::abs(origin-.04538555209)<1.e-5,"SiH2 Hessians or zero-point correction.");
        data.job.surface.maxIterations=0;
        const auto six=PresentProperties(data,{});
        PropertyDisplay d;
        d.maxQuanta=12;
        const auto twelve=PresentProperties(data,d);
        const auto full=PhosphorescenceLines(r,24,false);
        require(six.report.find("low Franck-Condon coverage")!=std::string::npos &&
            twelve.report.find("low Franck-Condon coverage")==std::string::npos &&
            full.retainedProbability>.999999 && std::abs(sum(twelve)-full.total)<1.e-5 &&
            std::abs(full.total-19.16690)<.01 && std::abs(sum(six)-full.total)<.001,
            "SiH2 retained vibrational probability or photon rate.");
        d.observable=Observation::Power;
        require(std::abs(sum(PresentProperties(data,d))-.66534)<.001,"SiH2 vibronic power.");
        std::cout<<"SiH2 vibronic phosphorescence "<<full.total<<" photons/s\n";
    }

    void vibronicControl(PhosphorescenceResult r)
    {
        // Synthetic coincident minima with equal curvatures. The only
        // appreciable Franck-Condon factor is 0->0. Shift the electronic
        // origin to exercise the per-line cube of the photon energy.
        r.singlet=r.triplet;
        r.singletGeometry=r.tripletGeometry;
        r.singletHessian=r.tripletHessian;
        r.singlet->point.totalHartree-=r.spinFreeVertical+.01;
        r.singlet->point.lowerSpinSquared=0.;
        const auto expected=PhosphorescenceLines(r,0,false);
        const auto bands=PhosphorescenceLines(r,3,false,{},2.*r.massesU);
        const auto power=PhosphorescenceLines(r,3,true,{},2.*r.massesU);
        require(expected.lines.size()==3 && std::abs(bands.retainedProbability-1.)<1.e-9 &&
            std::abs(bands.total-expected.total)<1.e-9 && bands.lines.size()==power.lines.size(),
            "Equal-mode limit, isotope replot or quantum cutoff in phosphorescence.");
        for (std::size_t i=0;i<bands.lines.size();++i)
            require(power.lines[i].weight==bands.lines[i].weight*bands.lines[i].energyHartree,
                "Wrong vibronic phosphorescence power.");
        std::size_t i=0;
        for (const auto& line:r.soc.lines) if (line.lowerState==0 && line.upperState<=3) {
            const double rate=line.getEinsteinA()/3.*std::pow((line.energy+.01)/line.energy,3);
            require(std::abs(expected.lines.at(i).energyHartree-line.energy-.01)<1.e-10 &&
                std::abs(expected.lines.at(i).weight-rate)<1.e-9,
                "Vibronic origin or photon-rate factor counted incorrectly.");
            ++i;
        }
        require(i==3,"Missing vibronic controls.");
    }
}

void runPhosphorescenceTests(const std::filesystem::path& sto)
{
    using namespace HartreeFock;
    Chemistry::Basis basis;
    basis.Load(sto.string());
    fullCIParents(basis);
    const auto job=boron(basis);
    preflight(job);
    std::istringstream input("3\nBH2+\nB 0 0 .41660957103\nH 0 1.61258903838 -1.5083047855\nH 0 -1.61258903838 -1.5083047855\n");
    const auto minimum=ReadXYZ(input,basis,GeometryUnit::Bohr,3,3);
    require(std::abs(fixedGeometry(job,minimum,false)-.13947614391)<1.e-6 &&
        fixedGeometry(job,minimum,true)<1.e-18,"BH2+ fixed-geometry rate or zero-coupling control.");
    auto off=job;
    off.surface.molecule=minimum;
    off.soc.charge=SpinOrbitCharge::Effective;
    off.soc.effectiveZ={{1,0.},{5,0.}};
    off.soc.source="Zero-coupling control";
    const auto dark=PresentProperties(CalculateProperties(off),{});
    require(sum(dark)<1.e-18 && dark.report.find(off.soc.source)!=std::string::npos,
        "Zero effective charges were lost in the relaxed SOC calculation.");

    int progress=0;
    auto data=CalculateProperties(job,nullptr,[&](const OptimizationStep&){++progress;});
    const auto& r=data.phosphorescence.value();
    require(progress>1 && r.triplet.converged && !r.singlet && r.tripletParent==1 &&
        r.tripletOverlap>.999999 && r.singletOverlap>.999999 &&
        std::abs(r.triplet.point.lowerSpinSquared-2.)<1.e-7 &&
        std::abs(r.triplet.point.totalHartree+25.05663377)<1.e-6 &&
        AnalyzeVibrations(data.geometry,r.tripletHessian).frequenciesCm.minCoeff()>1000.,
        "BH2+ triplet relaxation, assignment or mode classification.");
    const double separate=fixedGeometry(job,data.geometry,false);
    data.job.surface.maxIterations=0; // Replot must not depend on the HF solver.
    PropertyDisplay display;
    display.observable=Observation::Photons;
    const auto out=PresentProperties(data,display);
    const double rate=sum(out);
    require(out.lines.size()==3 && std::abs(rate-separate)<1.e-6 && std::abs(rate-.139476)<1.e-4 &&
        out.report.find("T1 parent")!=std::string::npos && out.report.find("T1 -> S0 totals")!=std::string::npos,
        "BH2+ relaxed emission differs from separate fixed-geometry SOC.");
    display.observable=Observation::Power;
    const auto power=PresentProperties(data,display);
    for (std::size_t i=0;i<out.lines.size();++i)
        require(power.lines.at(i).weight==out.lines[i].weight*out.lines[i].energyHartree,
            "Vertical photons to power conversion.");
    display.observable=Observation::Photons;
    display.populations.assign(r.soc.totalHartree.size(),0.);
    display.populations[0]=1.;
    require(sum(PresentProperties(data,display))==0.,"Ground population emitted a photon.");
    for (int i=0;i<=3;++i) display.populations[i]=std::numeric_limits<double>::max();
    require(std::abs(sum(PresentProperties(data,display))-.75*rate)<1.e-10,
        "Population normalization changed T1 emission.");
    display.populations[0]=-1.;
    reject([&]{PresentProperties(data,display);},"Invalid population accepted.");
    invariance(r,rate);
    vibronicControl(r);
    std::cout<<"BH2+ relaxed phosphorescence "<<rate<<" photons/s\n";
    silylene(basis);
}
