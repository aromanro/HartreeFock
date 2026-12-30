// Symmetry-adapted finite differences for linear O-C-O. Uses the repository's
// electronic energies and moments, angular momentum operator and IR solvers.
#pragma once
#include "Constants.h"
#include "Anharmonic.h"
#include "RestrictedHartreeFock.h"
#include "SCFCancellation.h"
#include "SpinOrbitalCCSD.h"
#include "CCWorkspace.h"
#include "SurfaceJobs.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <mutex>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace co2 {
using namespace HartreeFock;
using Eigen::VectorXd;
using Eigen::Vector3d;
using Eigen::MatrixXd;
using Sample=Eigen::Vector3d; // E, mu_x, mu_z


// Terrestrial isotopic composition (NIST). Retain the four most abundant
// species, including both choices of end for a single heavy oxygen.
struct Isotope {
    const char* name;
    double carbon,oxygen,fraction;
};
inline constexpr Isotope isotopes[]={
    {"626",12.,15.99491461957,.9893*.99757*.99757},
    {"636",13.00335483507,15.99491461957,.0107*.99757*.99757},
    {"628",12.,17.99915961286,2*.9893*.99757*.00205},
    {"627",12.,16.99913175650,2*.9893*.99757*.00038}
};

struct CO2 {
    static constexpr unsigned workspaceMiB=6144;
    const std::atomic_bool* cancel=nullptr;
    double probeStep=1.5;
    SurfaceSpec s;
    NormalModes m;
    MatrixXd D;
    double radius=1.16/Bohr;
    int jobs=0;
    PropertyProgress progress;
    std::optional<SurfacePoint> center;

    explicit CO2(const Chemistry::Basis& basis,bool spherical=false) : CO2() {
        std::istringstream input("3\nCO2\nO 0 0 -1.16\nC 0 0 0\nO 0 0 1.16\n");
        s.molecule=ReadXYZ(input,basis,GeometryUnit::Angstrom);
        s.molecule.spherical=spherical;
        s.method=PostHFMethod::MP2;
        s.maxIterations=240;
        if(!IsotopeMasses(s.molecule).isApprox(m.massesU))
            throw std::invalid_argument("Expected the reference O-C-O masses.");
    }

    CO2() {
        m.rotor=Rotor::Linear;
        m.massesU=Eigen::Vector3d(15.99491461957,12.,15.99491461957);
        m.axes<<0,1,0,0,0,1,1,0,0;
        // The two transverse bends and antisymmetric stretch have O atoms
        // moving in phase, with the C displacement fixed by translation.
        const double a=m.massesU[0], b=m.massesU[1];
        m.modes=MatrixXd::Zero(9,4);
        for(int i=0;i<3;++i) {
            const int j=i==2 ? 3 : i;
            m.modes(i,j)=m.modes(i+6,j)=std::sqrt(.5*b/(2*a+b));
            m.modes(i+3,j)=-std::sqrt(2*a/(2*a+b));
        }
        m.modes(8,2)=std::sqrt(.5);
        m.modes(2,2)=-m.modes(8,2);
        D=m.modes;
        for(int i=0;i<3;++i) D.middleRows(3*i,3)/=std::sqrt(m.massesU[i]*ElectronMassesPerU);
        m.cartesianModes=D;
    }
    VectorXd position(double bend,double sym,double asym) const {
        VectorXd x=D.col(0)*bend+D.col(2)*sym+D.col(3)*asym;
        x[2]-=radius;
        x[8]+=radius;
        return x;
    }

    // Include the packed AO table and a full restricted transformation
    // (also used on some SCF retries), spin amplitudes and working matrices.
    // The correction uses an additional, much larger CCSD(T) workspace.
    double workerBytes(bool correction) const {
        const int n=static_cast<int>(s.molecule.CountNumberOfContractedGaussians());
        const double pairs=.5*n*(n+1.),occ=11.,ov=occ*(n-occ);
        const double packed=4.*pairs*(pairs+1.);
        const double halfTransform=8.*(2.*pairs*n*occ+3.*ov*ov);
        const double fullTransform=8.*(1.5*pairs*pairs+16.*ov*ov);
        return 96.*1024*1024+packed+(std::max)(halfTransform,fullTransform)
            +(correction ? EOM::WorkspaceBytes(22,2*n-22) : 0.);
    }

    void run(std::size_t tasks,const std::string& stage,bool correction,
             const std::function<void(std::size_t,const std::atomic_bool*)>& job) const {
        const int workers=SurfaceJobCount(jobs,tasks,workerBytes(correction));
        // The worker limit was just evaluated for this stage. Passing zero
        // additional bytes avoids a second, possibly different memory sample.
        RunSurfaceJobs(workers,tasks,0.,stage+" ("+std::to_string(workers)+
                       (workers==1 ? " worker)" : " workers)"),progress,cancel,job);
    }

    Sample eval(double bend,double sym,double asym,bool dipole=true,
                const std::atomic_bool* groupCancel=nullptr) const {
        const auto x=position(bend,sym,asym);
        SurfaceSpec spec=s;
        spec.jobs=1;
        spec.progress={};
        if(dipole && (bend || asym) && spec.method==PostHFMethod::MP2)
            spec.dipoleMethod=DipoleMethod::RelaxedMP2;
        for(int retry=0;;++retry) {
            try {
                spec.seedFromAnchor=center.has_value() && !retry;
                auto p=EvaluateSurface(spec,x,spec.seedFromAnchor ? &*center : nullptr,groupCancel ? groupCancel : cancel);
                if(spec.dipoleMethod==DipoleMethod::RelaxedMP2 && p.dipoleSource!=DipoleSource::RelaxedMP2)
                    throw std::runtime_error("Missing relaxed MP2 dipole.");
                return {p.totalHartree,bend?p.dipole.x():0.,asym?p.dipole.z():0.};
            } catch(const std::runtime_error& error) {
                if(retry==3 || std::string(error.what())!="The SCF point did not converge.") throw;
                spec.mixing=retry==0?.45:.25;
                spec.initialGuess=retry==2?0.:.75;
                spec.useOrthonormalBasis=retry!=1;
                spec.maxDIISiterations=retry==0?40:0;
                spec.maxIterations=500;
            }
        }
    }
    // Both correlation energies use one RHF determinant in the same field.
    // The common nuclear term cancels in the difference. For an independent
    // MP2 dipole check the total field-dependent energy includes the nuclei.
    double fieldEnergy(const VectorXd& x,int axis,double strength,bool correction,
                       const std::atomic_bool* groupCancel=nullptr) const {
        auto molecule=MoleculeAt(s,x);
        molecule.ElectricField={axis==1 ? strength : 0.,0.,axis==2 ? strength : 0.};
        RestrictedHartreeFock hf(500);
        const auto stop=groupCancel ? groupCancel : cancel;
        SCFCancellation watch(stop,hf);
        hf.UseDIIS=true;
        hf.normalIterAfterDIIS=0;
        hf.alpha=.5;
        hf.initGuess=.75;
        hf.integralsRepository.SetUseLotsOfMemory(true);
        hf.Init(&molecule);
        if(!std::isfinite(hf.CalculateStable()) || !hf.converged)
            throw std::runtime_error("Finite-field RHF failed to converge.");
        const double mp=hf.CalculateMp2Energy();
        if(!correction) return hf.GetTotalEnergy()+mp+hf.GetNuclearElectricFieldEnergy();
        // The 75 Cartesian AOs of CO2/aug-cc-pVDZ require an estimated
        // 5936 MiB per correction. Keep this allowance local to this workflow.
        if(stop && *stop) throw std::runtime_error("Calculation cancelled.");
        SpinOrbitalCCSD solver(hf,workspaceMiB);
        const double ccsd=solver.solve();
        const double cc=ccsd+solver.triplesCorrection();
        if(!std::isfinite(cc-mp)) throw std::runtime_error("Nonfinite correlation energy.");
        return cc-mp;
    }
    void optimize(std::ostream* trace=nullptr,bool prepareAnchor=true) {
        // Newton step along the only totally symmetric coordinate.
        const double h=1.5;
        for(int it=0;it<10;++it) {
            double e[5];
            run(5,(s.method ? "Optimizing CO2 at MP2, step " : "Optimizing CO2 at RHF, step ")+std::to_string(it+1),false,
                [&](std::size_t i,const std::atomic_bool* stop) {
                    e[i]=eval(0,h*(int(i)-2),0,false,stop)[0];
                });
            if(trace) for(int i=0;i<5;++i)
                *trace<<std::setprecision(17)<<it<<','<<radius<<','<<h*(i-2)<<','<<e[i]<<std::endl;
            const double grad=(e[0]-e[4]+8*(e[3]-e[1]))/(12*h);
            const double curvature=(16*(e[3]+e[1])-30*e[2]-e[0]-e[4])/(12*h*h);
            if(!(curvature>0.)) throw std::runtime_error("Unstable symmetric stretch.");
            std::cerr<<"R "<<radius*Bohr<<" A   E "<<e[2]<<"   gradient per O "<<grad/(2*D(8,2))<<'\n';
            if(std::abs(grad/(2*D(8,2)))<1.e-7) {
                if(!prepareAnchor) return;
                // Project the same occupied subspace into each displaced
                // geometry. This is especially helpful with diffuse AOs.
                s.mixing=.5;
                s.useOrthonormalBasis=true;
                s.maxIterations=80;
                center=EvaluateSurface(s,position(0,0,0),nullptr,cancel);
                return;
            }
            radius-=D(8,2)*grad/curvature;
        }
        throw std::runtime_error("C-O optimization failed.");
    }

    // One coefficient per monomial in b = |Q_bend|, s = Q_sym and a = Q_asym.
    // Energy is even in b and a. The transverse dipole is parallel to Q_bend
    // and odd in b. The axial dipole is odd in a.
    // t[22] is the linear s term, needed when translating the correction.
    using Coeff=Eigen::Matrix<double,23,1>;
    static constexpr int grid[][3]={{0,0,0},{0,1,0},{0,-1,0},{0,2,0},{0,-2,0},
            {1,0,0},{2,0,0},{1,1,0},{1,-1,0},{0,0,1},{0,0,2},{0,1,1},{0,-1,1},{1,0,1}};
    // Integer multiples of the finer nuclear step and a signed field
    // direction (0, ±1 for x or ±2 for z). Shared points on both grids
    // are evaluated only once, including in the finite-field pass.
    using Probe=std::array<int,4>;
    using Corrections=std::map<Probe,double>;
    static constexpr double step=1.5, fieldStep=.0005;
    Coeff correctionSample(const Corrections& values,int stride,bool dipole) const {
        std::array<Sample,14> p;
        for(int i=0;i<14;++i) {
            const auto& g=grid[i];
            const auto energy=[&](int direction) {
                return values.at({stride*g[0],stride*g[1],stride*g[2],direction});
            };
            p[i].setZero();
            if(!dipole) p[i][0]=energy(0);
            else for(int axis:{1,2}) if(g[axis==1 ? 0 : 2])
                p[i][axis]=(energy(-axis)-energy(axis))/(2.*fieldStep);
        }
        return derivatives(probeStep*stride,p);
    }

    static std::vector<Probe> probes(bool dipole) {
        Corrections values;
        for(int stride:{1,2}) for(const auto& g:grid) {
            for(int axis:{0,1,-1,2,-2}) {
                if(dipole ? (!axis || !g[std::abs(axis)==1 ? 0 : 2]) : axis!=0) continue;
                values[{stride*g[0],stride*g[1],stride*g[2],axis}]=0.;
            }
        }
        std::vector<Probe> keys;
        for(const auto& entry:values) keys.push_back(entry.first);
        return keys;
    }

    double evaluateProbe(const Probe& key,const std::atomic_bool* groupCancel=nullptr) const {
        const auto [b,s,a,axis]=key;
        return fieldEnergy(position(probeStep*b,probeStep*s,probeStep*a),std::abs(axis),
                           axis<0 ? -fieldStep : fieldStep,true,groupCancel);
    }

    std::array<double,6> probeCoordinates(const Probe& key) const {
        const auto [b,s,a,axis]=key;
        return {radius,probeStep*b,probeStep*s,probeStep*a,std::abs(axis)==1 ? axis*fieldStep : 0.,
                std::abs(axis)==2 ? axis*.5*fieldStep : 0.};
    }

    void writeProbe(std::ostream& out,const Probe& key,double value) const {
        out<<std::setprecision(17);
        for(double x:probeCoordinates(key)) out<<x<<',';
        out<<value<<std::endl;
        if(!out) throw std::runtime_error("Cannot save CCSD(T) probe.");
    }

    Coeff fromProbes(const Corrections& values,bool dipole,Coeff* fine) const {
        const auto small=correctionSample(values,1,dipole);
        if(fine) *fine=small;
        return extrapolate(correctionSample(values,2,dipole),small);
    }

    Coeff correction(bool dipole,std::ostream* trace=nullptr,Coeff* fine=nullptr) const {
        if(!(probeStep>0. && std::isfinite(probeStep))) throw std::invalid_argument("Check grid settings.");
        const auto keys=probes(dipole);
        std::vector<std::optional<double>> results(keys.size());
        std::mutex writer;
        std::size_t next=0;
        run(keys.size(),dipole ? "CO2 CCSD(T) - MP2 finite-field dipoles" : "CO2 CCSD(T) - MP2 energies",true,
            [&](std::size_t i,const std::atomic_bool* stop) {
                const double value=evaluateProbe(keys[i],stop);
                // Preserve the deterministic, restartable CLI probe order
                // even if individual electronic jobs finish out of order.
                std::lock_guard lock(writer);
                results[i]=value;
                if(trace) while(next<results.size() && results[next]) {
                    writeProbe(*trace,keys[next],*results[next]);
                    ++next;
                }
            });
        Corrections values;
        for(std::size_t i=0;i<keys.size();++i) values.emplace(keys[i],results[i].value());
        return fromProbes(values,dipole,fine);
    }

    static Coeff extrapolate(const Coeff& coarse,const Coeff& fine) {
        Coeff t=(4*fine-coarse)/3.;
        for(int k:{0,3,7,12,16,22}) t[k]=(16*fine[k]-coarse[k])/15;
        return t;
    }

    Coeff sample(double h) const {
        if(!(h>0.) || !std::isfinite(h)) throw std::invalid_argument("Check grid settings.");
        std::array<Sample,14> p;
        run(p.size(),s.method ? "CO2 MP2 energies and relaxed dipoles" : "CO2 RHF energies and dipoles",false,
            [&](std::size_t i,const std::atomic_bool* stop) {
                p[i]=eval(h*grid[i][0],h*grid[i][1],h*grid[i][2],true,stop);
            });
        return derivatives(h,p);
    }

    // Two 14-point grids share five geometries. Keep the finite-difference
    // reductions in their original order, independent of the worker count.
    Coeff extrapolatedGrid(double h) const {
        if(!(h>0.) || !std::isfinite(h)) throw std::invalid_argument("Check grid settings.");
        auto keys=probes(false);
        // Start the more expensive relaxed dipoles before energy-only jobs.
        std::stable_partition(keys.begin(),keys.end(),[](const Probe& p) { return p[0] || p[2]; });
        std::vector<Sample> values(keys.size());
        run(keys.size(),"CO2 MP2 energies and relaxed dipoles",false,
            [&](std::size_t i,const std::atomic_bool* stop) {
                const auto& p=keys[i];
                values[i]=eval(h*p[0],h*p[1],h*p[2],true,stop);
            });
        auto at=[&](int stride) {
            std::array<Sample,14> samples;
            for(std::size_t i=0;i<samples.size();++i) {
                const auto& g=grid[i];
                const Probe key={stride*g[0],stride*g[1],stride*g[2],0};
                const auto index=std::find(keys.begin(),keys.end(),key)-keys.begin();
                samples[i]=values.at(index);
            }
            return derivatives(stride*h,samples);
        };
        return extrapolate(at(2),at(1));
    }

    static Coeff derivatives(double h,std::array<Sample,14> p) {
        // t[0:3] holds s², s³, s⁴. For x = b then a, store nine
        // coefficients starting at j = 3 then 12. The energy terms are
        // x², x⁴, x²s and x²s². The corresponding dipole component has
        // x, x³, xs, xs² and xy², with y the other coordinate. The last
        // energy coefficient t[21] multiplies b²a².
        for(int i=1;i<14;++i) p[i][0]-=p[0][0];
        double h2=h*h,h3=h2*h,h4=h2*h2;
        const double s1=.5*(p[1][0]+p[2][0]),s2=.5*(p[3][0]+p[4][0]);
        Coeff t;
        t[22]=(p[4][0]-p[3][0]+8*(p[1][0]-p[2][0]))/(12*h);
        t[0]=(16*s1-s2)/(12*h2);
        t[1]=((p[3][0]-p[4][0])-2*(p[1][0]-p[2][0]))/(12*h3);
        t[2]=(s2-4*s1)/(12*h4);
        for(int k=0;k<2;++k) {
            int j=3+9*k, i=5+4*k, axis=1+k;
            const auto &u=p[i],&v=p[i+1],&plus=p[i+2],&minus=p[i+3];
            t[j]=(16*u[0]-v[0])/(12*h2); // b^2 or a^2
            t[j+1]=(v[0]-4*u[0])/(12*h4);
            t[j+2]=(plus[0]-minus[0]-p[1][0]+p[2][0])/(2*h3);
            t[j+3]=(.5*(plus[0]+minus[0])-s1-u[0])/h4;
            t[j+4]=(8*u[axis]-v[axis])/(6*h);
            t[j+5]=(v[axis]-2*u[axis])/(6*h3);
            t[j+6]=(plus[axis]-minus[axis])/(2*h2);
            t[j+7]=(.5*(plus[axis]+minus[axis])-u[axis])/h3;
            t[j+8]=(p[13][axis]-u[axis])/h3;
        }
        t[21]=(p[13][0]-p[5][0]-p[9][0])/h4;
        std::cerr<<"Sampled step "<<h<<" in mass-weighted atomic units\n";
        return t;
    }

    // Both surfaces use the same masses and axes. Translate s -> s+d in
    // the truncated potential and dipole polynomials (constant E omitted).
    static Coeff translate(const Coeff& t,double d) {
        Coeff r=t;
        r[22]+=d*(2*t[0]+d*(3*t[1]+4*d*t[2]));
        r[0]+=d*(3*t[1]+6*d*t[2]);
        r[1]+=4*d*t[2];
        for(int j:{3,12}) {
            r[j]+=d*(t[j+2]+d*t[j+3]);
            r[j+2]+=2*d*t[j+3];
            r[j+4]+=d*(t[j+6]+d*t[j+7]);
            r[j+6]+=2*d*t[j+7];
        }
        return r;
    }

    // Add CCSD(T) - MP2 in physical mass-weighted coordinates, relax along
    // the totally symmetric stretch, then recenter before converting to q.
    Coeff combine(const Coeff& mp2,double deltaRadius,const Coeff& delta) {
        const double ds=D(8,2);
        const double offset=(radius-deltaRadius)/ds;
        if(std::abs(offset)>15.) throw std::invalid_argument("Correction grid too far from the MP2 minimum.");
        const Coeff sum=mp2+translate(delta,offset);
        double d=0.;
        for(int step=0;step<12;++step) {
            const auto v=translate(sum,d);
            if(!(v[0]>0.) || std::abs(d)>15. || std::abs(d+offset)>15.)
                throw std::runtime_error("Composite potential has no nearby minimum.");
            if(std::abs(v[22])<1.e-12) {
                radius+=ds*d;
                return v;
            }
            d-=v[22]/(2*v[0]);
        }
        throw std::runtime_error("Composite optimization failed.");
    }

    AnharmonicField field(const Coeff& t) {
        if(!t.allFinite() || !std::isfinite(radius) || !(radius>0.))
            throw std::invalid_argument("Invalid field or bond length.");
        const double B=Spectral::wavenumberPerHartree/(4.*m.massesU[0]*ElectronMassesPerU*radius*radius);
        m.rotationalCm<<0,B,B;
        AnharmonicField f;
        f.modes={0,1,2,3};
        Eigen::Vector4d w(2*t[3],2*t[3],2*t[0],2*t[12]);
        if(w.minCoeff()<=0.) throw std::runtime_error("Unstable harmonic modes.");
        w=w.array().sqrt();
        m.frequenciesCm=f.frequenciesCm=w*Spectral::wavenumberPerHartree;
        f.cubicCm.setZero(4,16);
        f.quarticCm.setZero(16,16);
        f.dipole1.setZero(3,4);
        f.dipole2.setZero(3,16);
        f.dipole3.setZero(3,64);
        // Convert Taylor coefficients in Q to actual derivatives in q=sqrt(w)Q.
        auto term=[&](double value,int axis,std::vector<int> modes) {
            std::sort(modes.begin(),modes.end());
            int n=int(modes.size()),repeat=1;
            for(int i=0;i<n;++i) {
                repeat=i && modes[i]==modes[i-1] ? repeat+1 : 1;
                value*=repeat/std::sqrt(w[modes[i]]);
            }
            do {
                int index=0;
                for(int i:modes) index=index*4+i;
                if(axis<0) {
                    auto& target=n==3?f.cubicCm:f.quarticCm;
                    target(index/16,index%16)=Spectral::wavenumberPerHartree*value;
                } else (n==1?f.dipole1:n==2?f.dipole2:f.dipole3)(axis,index)=value;
            } while(std::next_permutation(modes.begin(),modes.end()));
        };
        term(t[1],-1,{2,2,2});
        term(t[2],-1,{2,2,2,2});
        term(2*t[4],-1,{0,0,1,1});
        for(int axis=0;axis<3;++axis) {
            const int k=axis==2 ? 3 : axis, j=k==3 ? 12 : 3;
            term(t[j+1],-1,{k,k,k,k});
            term(t[j+2],-1,{k,k,2});
            term(t[j+3],-1,{k,k,2,2});
            term(t[j+4],axis,{k});
            term(t[j+5],axis,{k,k,k});
            term(t[j+6],axis,{k,2});
            term(t[j+7],axis,{k,2,2});
            if(k<2) {
                term(t[21],-1,{k,k,3,3});
                term(t[j+5],axis,{k,1-k,1-k});
                term(t[j+8],axis,{k,3,3});
                term(t[20],2,{3,k,k});
            }
        }
        SetVibrationalAngularMomentum(f,m);
        m.intensitiesKmPerMol=(f.dipole1.colwise().squaredNorm().transpose().array()*w.array())*IRKmPerMolFactor;
        m.intensities=m.intensitiesKmPerMol/IRKmPerMolFactor;
        m.dipoleDerivatives=f.dipole1*w.array().sqrt().matrix().asDiagonal();
        return f;
    }
};

struct Grid {
    double radius; // bohr
    CO2::Coeff t;
    std::string basis;

    // V1 fields predate the angular switch. A plain basis name denotes
    // Cartesian shells even when the corresponding .nw file says SPHERICAL.
    static bool sphericalLabel(std::string_view label) {
        constexpr std::string_view harmonic="harmonic ";
        while(label.starts_with(harmonic)) label.remove_prefix(harmonic.size());
        return label.starts_with("spherical ");
    }

    bool spherical() const { return sphericalLabel(basis); }

    void requireConvention(bool expected) const {
        if(spherical()!=expected)
            throw std::invalid_argument("Incompatible CO2 angular convention. Expected "+
                std::string(expected ? "spherical" : "Cartesian")+" functions for "+basis+".");
    }
};

inline Grid loadGrid(const std::filesystem::path& file,bool correction,std::string* kind=nullptr) {
    std::ifstream in(file);
    in.imbue(std::locale::classic());
    const auto utf8=file.u8string();
    const std::string path(utf8.begin(),utf8.end());
    std::string type,extra;
    Grid g;
    if(!(in>>type>>std::quoted(g.basis)>>g.radius) ||
       (correction ? (type!="CO2-delta-v1" && type!="CO2-delta-mu-v1") :
                     (type!="CO2-mp2-v1" && type!="CO2-hybrid-v1")) ||
       !(g.radius>0.) || !std::isfinite(g.radius))
        throw std::invalid_argument("Missing or incorrect field header in "+path);
    if(type=="CO2-hybrid-v1") {
        // A hybrid can change the basis size, but both sets of derivatives
        // must describe the same angular convention.
        constexpr std::string_view separator=" / higher orders and dipole ";
        std::string_view label=g.basis;
        for(auto pos=label.find(separator); pos!=std::string_view::npos; pos=label.find(separator)) {
            label.remove_prefix(pos+separator.size());
            if(Grid::sphericalLabel(label)!=g.spherical())
                throw std::invalid_argument("Mixed angular conventions in hybrid CO2 field "+path);
        }
    }
    for(auto& x:g.t)
        if(!(in>>x) || !std::isfinite(x)) throw std::invalid_argument("Invalid coefficient in "+path);
    if(in>>extra) throw std::invalid_argument("Unexpected data in "+path);
    if(kind) *kind=type;
    std::cerr<<type<<"  "<<g.basis<<"  R = "<<g.radius*Bohr<<" A\n";
    return g;
}

inline void writeGrid(const std::string& path,const std::string& method,const Grid& g) {
    if(!g.t.allFinite()) throw std::runtime_error("Nonfinite field.");
    std::ofstream out(path);
    out<<std::setprecision(17)<<"CO2-"<<method<<"-v1 "
       <<std::quoted(g.basis)<<'\n'<<g.radius<<'\n'<<g.t<<std::endl;
    if(!out) throw std::runtime_error("Cannot write "+path);
}
} // namespace co2
