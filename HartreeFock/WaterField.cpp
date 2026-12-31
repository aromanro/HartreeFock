#include "WaterField.h"
#include "RestrictedHartreeFock.h"
#include "SCFCancellation.h"
#include "SpinOrbitalCCSD.h"
#include "CCWorkspace.h"
#include <algorithm>
#include <set>
#include <iomanip>
#include <istream>
#include <ostream>
#include <stdexcept>

namespace HartreeFock::water {
namespace {
    constexpr double electricStep=.0005;
    constexpr unsigned maxWorkspaceMiB=6144;
    using Stop=const std::atomic_bool*;
    SurfacePoint mp2(const SurfaceSpec& s,const Eigen::VectorXd& q,bool dipole,
                     const std::atomic_bool* stop) {
        SurfaceSpec spec=s;
        spec.method=PostHFMethod::MP2;
        spec.dipoleMethod=dipole ? DipoleMethod::RelaxedMP2 : DipoleMethod::Default;
        spec.jobs=1;
        spec.progress={};
        return EvaluateSurface(spec,q,nullptr,stop);
    }

    // Signed field axis: 0 = energy, +/-1 = x, +/-2 = y.
    using Point=std::array<int,4>;
    double deltaEnergy(const SurfaceSpec& s,const Eigen::VectorXd& x,int axis,Stop stop) {
        auto m=MoleculeAt(s,x);
        const double f=axis<0 ? -electricStep : electricStep;
        m.ElectricField={std::abs(axis)==1 ? f : 0.,std::abs(axis)==2 ? f : 0.,0.};
        RestrictedHartreeFock hf(500);
        SCFCancellation watch(stop,hf);
        hf.UseDIIS=true;
        hf.normalIterAfterDIIS=0;
        hf.alpha=.5;
        hf.initGuess=.75;
        hf.integralsRepository.SetUseLotsOfMemory(true);
        hf.Init(&m);
        if(!std::isfinite(hf.CalculateStable()) || !hf.converged)
            throw std::runtime_error("H2O field calculation did not converge.");
        const double mp=hf.CalculateMp2Energy();
        SpinOrbitalCCSD cc(hf,maxWorkspaceMiB);
        const double ccsd=cc.solve();
        const double delta=ccsd+cc.triplesCorrection()-mp;
        if(!std::isfinite(delta)) throw std::runtime_error("Invalid CCSD(T) correction.");
        return delta;
    }

    // Only the x component changes sign on exchanging the two H atoms.
    template<class F> void terms(F func) {
        for(int component=0;component<3;++component) {
            const int d=component ? 3 : 6;
            for(int i=0;i<=d;++i) for(int j=0;j<=d-i;++j)
                for(int k=component==1 ? 1 : 0;k<=d-i-j;k+=2)
                    func(component,Index{i,j,k});
        }
    }

    // Central derivative coefficients including the Taylor factorial.
    using Stencil=std::vector<std::pair<int,double>>;
    const Stencil weights[]={
        {{0,1.}},{{-1,-.5},{1,.5}},{{-1,.5},{0,-1.},{1,.5}},
        {{-2,-1./12},{-1,1./6},{1,-1./6},{2,1./12}},
        {{-2,1./24},{-1,-1./6},{0,.25},{1,-1./6},{2,1./24}},
        {{-3,-1./240},{-2,4./240},{-1,-5./240},{1,5./240},{2,-4./240},{3,1./240}},
        {{-3,1./720},{-2,-6./720},{-1,15./720},{0,-20./720},{1,15./720},{2,-6./720},{3,1./720}}
    };
    template<class F> double coefficient(int component,Index powers,int stride,double step,F value) {
        const auto [i,j,k]=powers;
        // High derivatives amplify cancellation. Double both displacements
        // for quintic and sextic terms, retaining two nested stencils.
        if(i+j+k>4) stride*=2;
        double result=0.;
        for(auto [u,a]:weights[i]) for(auto [v,b]:weights[j]) for(auto [w,c]:weights[k]) {
            if(!w && component==1) continue;
            const int sign=w<0 && component==1 ? -1 : 1;
            result+=a*b*c*sign*value(Point{u*stride,v*stride,std::abs(w)*stride,0},component);
        }
        return result/std::pow(step*stride,i+j+k);
    }
}

// Only the two A1 components of the gradient survive C2v symmetry.
// Use independent central differences for the gradient and Hessian.
Geometry optimize(const SurfaceSpec& s,Geometry g,const std::atomic_bool* cancel,
                  std::ostream* trace) {
    if(trace) *trace<<"iteration,x_bohr,y_bohr,r_angstrom,angle_deg,energy_hartree,step_bohr,gx,gy,hxx,hxy,hyy\n"
                    <<std::setprecision(15);
    for(int iter=0;iter<10;++iter) {
        const double h=iter==0 ? .006 : .001;
        double e[9];
        RunSurfaceJobs(s.jobs,9,SurfaceJobBytes(s),"Optimizing H2O at MP2, step "+std::to_string(iter+1),
            s.progress,cancel,[&](std::size_t i,const std::atomic_bool* stop) {
                Geometry p{g.x+(int(i%3)-1)*h,g.y+(int(i/3)-1)*h};
                e[i]=mp2(s,p.coordinates(),false,stop).totalHartree;
            });
        double gx=(e[5]-e[3])/(2*h),gy=(e[7]-e[1])/(2*h);
        double a=(e[5]+e[3]-2*e[4])/(h*h),b=(e[8]-e[6]-e[2]+e[0])/(4*h*h),
               c=(e[7]+e[1]-2*e[4])/(h*h),det=a*c-b*b;
        if(trace) *trace<<iter+1<<','<<g.x<<','<<g.y<<','<<g.bond()<<','<<g.angle()<<','<<e[4]
                        <<','<<h<<','<<gx<<','<<gy<<','<<a<<','<<b<<','<<c<<std::endl;
        if(!(a>0. && det>0.)) throw std::runtime_error("H2O Hessian is not positive definite.");
        double dx=(b*gy-c*gx)/det,dy=(b*gx-a*gy)/det;
        if(iter && std::hypot(dx,dy)<1.e-6) return g;
        if(!(std::hypot(dx,dy)<.25)) throw std::runtime_error("Start closer to a bent H2O minimum.");
        g.x+=dx;
        g.y+=dy;
    }
    throw std::runtime_error("H2O geometry failed to converge.");
}

Grid sample(const SurfaceSpec& s,Geometry origin,const std::string& basis,bool correction,
            Stop cancel,Grid* fine,std::ostream* trace) {
    if(!s.molecule.spherical || s.molecule.atoms.size()!=3 || s.molecule.atoms[0].Z!=8 ||
        s.molecule.atoms[1].Z!=1 || s.molecule.atoms[2].Z!=1 || !s.restricted ||
        s.molecule.alphaElectrons!=5 || s.molecule.betaElectrons!=5 || s.scalarCorrection ||
        s.molecule.ElectricField.X || s.molecule.ElectricField.Y || s.molecule.ElectricField.Z ||
        s.quantity!=CIScanQuantity::GroundTotal || !(origin.x>0. && origin.y>0.))
        throw std::invalid_argument("Water fields require closed-shell spherical O H H.");
    const double h=.015;
    SurfaceSpec spec=s;
    spec.method=correction ? PostHFMethod::CCSD_T : PostHFMethod::MP2;
    if(correction) EOM::CheckWorkspace(10,2*int(s.molecule.CountNumberOfContractedGaussians())-10,maxWorkspaceMiB);
    std::set<Point> unique;
    terms([&](int component,Index powers) {
        for(int stride:{1,2}) coefficient(component,powers,stride,h,[&](Point p,int n) {
            if(correction && n) {
                p[3]=-n;
                unique.insert(p);
                p[3]=n;
            }
            unique.insert(p);
            return 0.;
        });
    });
    const std::vector<Point> keys(unique.begin(),unique.end());
    std::vector<Eigen::Vector3d> values(keys.size());
    RunSurfaceJobs(spec.jobs,keys.size(),SurfaceJobBytes(spec),
        correction ? "H2O CCSD(T) - MP2 energies and fields" : "H2O MP2 energies and relaxed dipoles",
        spec.progress,cancel,[&](size_t i,Stop stop) {
            const auto [u,v,w,axis]=keys[i];
            Geometry g{origin.x+h*u,origin.y+h*v};
            auto x=g.coordinates();
            x[3]+=h*w;
            x[6]+=h*w;
            if(correction) values[i]={deltaEnergy(spec,x,axis,stop),0.,0.};
            else {
                const auto p=mp2(spec,x,true,stop);
                if(p.dipoleSource!=DipoleSource::RelaxedMP2) throw std::runtime_error("Missing relaxed MP2 dipole.");
                values[i]={p.totalHartree,p.dipole.x(),p.dipole.y()};
            }
        });
    std::map<Point,Eigen::Vector3d> data;
    if(trace) *trace<<"dx,dy,offset,field_axis,energy,mu_x,mu_y\n"<<std::setprecision(17);
    for(size_t i=0;i<keys.size();++i) {
        data.emplace(keys[i],values[i]);
        if(trace) {
            const auto [u,v,w,axis]=keys[i];
            *trace<<h*u<<','<<h*v<<','<<h*w<<','<<axis<<','<<values[i][0]<<',';
            if(!correction) *trace<<values[i][1];
            *trace<<',';
            if(!correction) *trace<<values[i][2];
            *trace<<'\n';
        }
    }
    auto read=[&](Point p,int n) {
        if(!correction || !n) return data.at(p)[n];
        p[3]=-n;
        double minus=data.at(p)[0];
        p[3]=n;
        return (minus-data.at(p)[0])/(2*electricStep);
    };
    Grid result{origin,basis,correction};
    if(fine) {
        *fine=result;
        fine->extrapolated=false;
    }
    terms([&](int component,Index i) {
        const double small=coefficient(component,i,1,h,read);
        const double large=coefficient(component,i,2,h,read);
        result.field[component][i]=(4*small-large)/3;
        if(fine) fine->field[component][i]=small;
    });
    return result;
}

void save(const Grid& g,std::ostream& out) {
    out<<std::setprecision(17)<<"H2O-2 spherical "<<(g.correction ? "delta" : "mp2")
       <<(g.extrapolated ? " richardson" : " fine")
       <<' '<<std::quoted(g.basis)<<' '<<g.origin.x<<' '<<g.origin.y<<'\n';
    terms([&](int n,Index p) {
        out<<n<<' '<<p[0]<<' '<<p[1]<<' '<<p[2]<<' '<<g.field[n].at(p)<<'\n';
    });
    if(!out) throw std::runtime_error("Could not save H2O field.");
}

Grid load(std::istream& in,bool correction) {
    Grid g;
    g.correction=correction;
    std::string version,angular,kind,step;
    if(!(in>>version>>angular>>kind>>step>>std::quoted(g.basis)>>g.origin.x>>g.origin.y) ||
        version!="H2O-2" || angular!="spherical" || kind!=(correction ? "delta" : "mp2") ||
        (step!="richardson" && step!="fine") ||
        g.basis.empty() || !(g.origin.x>0. && g.origin.y>0. && g.origin.bond()<2.))
        throw std::invalid_argument("Expected the matching spherical H2O field file.");
    g.extrapolated=step=="richardson";
    terms([&](int n,Index p) {
        int component;
        Index index;
        double x;
        if(!(in>>component>>index[0]>>index[1]>>index[2]>>x) || component!=n || index!=p || !std::isfinite(x))
            throw std::invalid_argument("Corrupt or incomplete H2O field.");
        g.field[n][p]=x;
    });
    if(in>>kind) throw std::invalid_argument("Unexpected H2O field data.");
    return g;
}

namespace {
    // Truncated multivariate Taylor arithmetic. It lets us rotate the
    // displaced H-H frame into the equilibrium (Eckart) frame before
    // differentiating the potential and the two dipole components.
    struct Series {
        Polynomial t;
        Series(double value=0.) { t[{}]=value; }
        double derivative(Index p) const {
            auto it=t.find(p);
            if(it==t.end()) return 0.;
            constexpr double factorial[]={1.,1.,2.,6.,24.,120.,720.};
            return it->second*factorial[p[0]]*factorial[p[1]]*factorial[p[2]];
        }
    };
    Series operator+(Series a,const Series& b) {
        for(auto& [p,x]:b.t) a.t[p]+=x;
        return a;
    }
    Series operator*(const Series& a,const Series& b) {
        Series result;
        for(auto& [i,x]:a.t) for(auto& [j,y]:b.t) {
            Index p{i[0]+j[0],i[1]+j[1],i[2]+j[2]};
            if(p[0]+p[1]+p[2]<=6) result.t[p]+=x*y;
        }
        return result;
    }
    Series operator-(const Series& a,const Series& b) { return a+(-1.)*b; }

    Series compose(const Polynomial& t,const Series& u,const Series& v,const Series& w) {
        Series result;
        for(auto& [p,value]:t) {
            Series a(value);
            for(int i=0;i<p[0];++i) a=a*u;
            for(int i=0;i<p[1];++i) a=a*v;
            for(int i=0;i<p[2];++i) a=a*w;
            result=result+a;
        }
        return result;
    }

    Geometry minimum(const Polynomial& potential,Geometry g) {
        double u=0.,v=0.;
        for(int iter=0;iter<10;++iter) {
            Series x(u), y(v);
            x.t[{1,0,0}]=1.;
            y.t[{0,1,0}]=1.;
            const Series e=compose(potential,x,y,0.);
            const double a=e.derivative({2,0,0}),b=e.derivative({1,1,0}),c=e.derivative({0,2,0});
            const double det=a*c-b*b;
            if(!(a>0. && det>0. && std::hypot(u,v)<.05))
                throw std::runtime_error("H2O field has no nearby symmetric minimum.");
            const double gx=e.derivative({1,0,0}),gy=e.derivative({0,1,0});
            if(std::hypot(gx,gy)<1.e-12) return {g.x+u,g.y+v};
            u+=(b*gy-c*gx)/det;
            v+=(b*gx-a*gy)/det;
        }
        throw std::runtime_error("Failed to recenter H2O field.");
    }
}

Model assemble(const SurfaceSpec& s,const Grid& mp,const Grid* delta,const Eigen::VectorXd& massesU) {
    if(s.molecule.atoms.size()!=3 || s.molecule.atoms[0].Z!=8 ||
        s.molecule.atoms[1].Z!=1 || s.molecule.atoms[2].Z!=1)
        throw std::invalid_argument("Water fields require O H H in that order.");
    if(mp.correction || (delta && (!delta->correction ||
        std::hypot(delta->origin.x-mp.origin.x,delta->origin.y-mp.origin.y)>1.e-10)))
        throw std::invalid_argument("H2O base and correction must share the same MP2 geometry.");
    auto t=mp.field;
    if(delta) for(int n=0;n<3;++n) for(auto& [p,x]:delta->field[n]) t[n][p]+=x;
    Model model;
    const auto g=model.geometry=minimum(t[0],mp.origin);
    const auto m=MoleculeAt(s,g.coordinates());
    const double du=g.x-mp.origin.x,dv=g.y-mp.origin.y;
    Series u(du),v(dv),w;
    u.t[{1,0,0}]=v.t[{0,1,0}]=w.t[{0,0,1}]=1.;
    const auto energy=compose(t[0],u,v,w);
    const auto mx=compose(t[1],u,v,w),my=compose(t[2],u,v,w);
    model.energy=energy.derivative({});
    model.dipole=my.derivative({});

    // Derivatives of half the H-H distance, the perpendicular altitude
    // and the midpoint offset along H-H. Gradients vanish at equilibrium.
    Eigen::MatrixXd jac=Eigen::MatrixXd::Zero(3,9);
    jac(0,3)=.5; jac(0,6)=-.5;
    jac(1,1)=-1.; jac(1,4)=jac(1,7)=.5;
    jac(2,0)=-1.; jac(2,3)=jac(2,6)=.5;
    jac(2,4)=.5*g.y/g.x; jac(2,7)=-jac(2,4);
    Eigen::Matrix3d h,mu=Eigen::Matrix3d::Zero();
    for(int i=0;i<3;++i) {
        Index p{};
        ++p[i];
        mu(0,i)=mx.derivative(p);
        mu(1,i)=my.derivative(p);
        for(int j=0;j<3;++j) {
            auto q=p;
            ++q[j];
            h(i,j)=energy.derivative(q);
        }
    }
    Eigen::MatrixXd dm=mu*jac;
    dm(0,4)-=.5*model.dipole/g.x;
    dm(0,7)+=.5*model.dipole/g.x;
    auto& modes=model.modes;
    modes=AnalyzeVibrations(m,jac.transpose()*h*jac,dm,massesU);
    if(modes.frequenciesCm.size()!=3 || !(modes.frequenciesCm.minCoeff()>0.) ||
       !modes.frequenciesCm.allFinite() || (!massesU.size() && modes.exchangeAxis<0))
        throw std::runtime_error("Check the water minimum, frequencies and isotope masses.");

    // Dimensionless normal coordinates displace all three atoms. For each
    // distortion rotate the half H-H vector onto x, then undo the rotation
    // on the sampled dipole. Retain the potential through sixth degree.
    std::array<Series,9> d;
    for(int i=0;i<3;++i) {
        const double scale=std::sqrt(Spectral::wavenumberPerHartree/modes.frequenciesCm[i]);
        Index p{};
        ++p[i];
        for(int j=0;j<9;++j) d[j].t[p]=modes.cartesianModes(j,i)*scale;
    }
    const Series dx=.5*(d[3]-d[6]),dy=.5*(d[4]-d[7]);
    const Series vx=.5*(d[3]+d[6])-d[0],vy=g.y+.5*(d[4]+d[7])-d[1];
    const Series r=(-1./g.x)*dx;
    const Series slope=(1./g.x)*dy*(1.+r+r*r+r*r*r+r*r*r*r+r*r*r*r*r);
    const Series square=slope*slope;
    const Series cosine=1.-.5*square+.375*square*square-.3125*square*square*square,sine=slope*cosine;
    const Series x=(g.x+dx)*cosine+dy*sine-mp.origin.x;
    const Series y=vy*cosine-vx*sine-mp.origin.y;
    const Series a=vx*cosine+vy*sine;
    const Series e=compose(t[0],x,y,a),px=compose(t[1],x,y,a),py=compose(t[2],x,y,a);
    const Series moments[]={px*cosine-py*sine,px*sine+py*cosine};
    auto& f=model.field;
    f.modes={0,1,2};
    f.frequenciesCm=modes.frequenciesCm;
    f.numerical=true;
    f.cubicCm.resize(3,9);
    f.quarticCm.resize(9,9);
    f.dipole1.setZero(3,3);
    f.dipole2.setZero(3,9);
    f.dipole3.setZero(3,27);
    for(int degree=1,count=3;degree<=4;++degree,count*=3) for(int i=0;i<count;++i) {
        Index p{};
        int k=i;
        for(int j=0;j<degree;++j) { ++p[k%3]; k/=3; }
        const double val=e.derivative(p)*Spectral::wavenumberPerHartree;
        if(degree==2 && std::abs(val-(i/3==i%3 ? f.frequenciesCm[i%3] : 0.))>1.e-5)
            throw std::runtime_error("Inconsistent water normal-coordinate Hessian.");
        if(degree==3) f.cubicCm(i/9,i%9)=val;
        if(degree==4) f.quarticCm(i/9,i%9)=val;
        if(degree<=3) for(int j=0;j<2;++j)
            (degree==1 ? f.dipole1 : degree==2 ? f.dipole2 : f.dipole3)(j,i)=moments[j].derivative(p);
    }
    for(int i=0;i<3;++i) {
        const double scale=std::sqrt(Spectral::wavenumberPerHartree/f.frequenciesCm[i]);
        if((f.dipole1.col(i)-modes.dipoleDerivatives.col(i)*scale).norm()>1.e-9)
            throw std::runtime_error("Inconsistent water dipole transformation.");
    }
    for(const auto& [powers,value]:e.t) {
        if(powers[0]+powers[1]+powers[2]<5 || !value) continue;
        std::vector<int> indices;
        for(int i=0;i<3;++i) indices.insert(indices.end(),powers[i],i);
        f.higherPotential.push_back({indices,value*Spectral::wavenumberPerHartree});
    }
    SetVibrationalAngularMomentum(f,modes);
    return model;
}
}
