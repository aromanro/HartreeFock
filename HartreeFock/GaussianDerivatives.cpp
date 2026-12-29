#include "GaussianDerivatives.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace HartreeFock::Deriv {
namespace {
    using Primitive = Orbitals::GaussianOrbital;
    using Q = Orbitals::QuantumNumbers::QuantumNumbers;
    using V = Vector3D<double>;
    double weight(const Primitive& g) { return g.normalizationFactor*g.coefficient; }
    Q extend(Q q, int n) { q.l+=n; q.m+=n; q.n+=n; return q; }
    unsigned& power(Q& q,int a) { return a==0 ? q.l : (a==1 ? q.m : q.n); }
    double component(const V& v,int a) { return a==0 ? v.X : (a==1 ? v.Y : v.Z); }

    // Differentiate the polynomial times its exponential. The primitive
    // normalization belongs to the original powers, also for repeated shifts.
    template<class F>
    double shift(Q& q,double alpha,int axis,const F& f)
    {
        if (axis<0) return f();
        auto& n=power(q,axis);
        const auto initial=n;
        ++n;
        double result=2*alpha*f();
        if (initial) {
            n=initial-1;
            result-=initial*f();
        }
        n=initial;
        return result;
    }

    template<size_t N, class F>
    void accumulate(Integral& out,double w,const std::array<const Primitive*,N>& g,
        int origin,const F& evaluate)
    {
        std::array<Q,N> q;
        for (size_t s=0;s<N;++s) q[s]=g[s]->angularMomentum;
        auto raw=[&] { return evaluate(q); };
        out.value+=w*raw();
        // Differentiate in coordinates relative to one center. Translational
        // invariance gives its derivative as minus the sum of the others.
        // The Coulomb operator fixes this center for nuclear attraction.
        for(int i=0;i<3*int(N);++i) {
            int a=g[i/3]->centerID;
            if (a==origin) continue;
            const int x=3*a+i%3, xo=3*origin+i%3;
            const auto v=w*shift(q[i/3],g[i/3]->alpha,i%3,raw);
            out.first[x]+=v;
            if (origin>=0) out.first[xo]-=v;
            if (!out.second.size()) continue;
            for(int j=0;j<=i;++j) {
                int b=g[j/3]->centerID;
                if (b==origin) continue;
                const int y=3*b+j%3, yo=3*origin+j%3;
                const auto t=w*shift(q[i/3],g[i/3]->alpha,i%3,[&] {
                    return shift(q[j/3],g[j/3]->alpha,j%3,raw);
                });
                auto add=[&](int r,int c,double value) {
                    out.second(r,c)+=value;
                    if(i!=j) out.second(c,r)+=value;
                };
                add(x,y,t);
                if (origin>=0) {
                    add(xo,y,-t); add(x,yo,-t); add(xo,yo,t);
                }
            }
        }
    }

    // Hermite Gaussian coefficients for all shifted powers of a primitive pair.
    // The pair exponential is applied once outside the three axis tables.
    struct Axis {
        int n, width;
        std::vector<double> coeff;
        double* at(int i,int j) { return &coeff[(i*n+j)*width]; }
        void init(int a,int b,double pa,double pb,double p)
        {
            n=b+1;
            width=a+b+2;
            coeff.assign((a+1)*n*width,0.);
            at(0,0)[0]=1.;
            for (int i=0;i<=a;++i) for(int j=0;j<=b;++j) {
                if (!i && !j) continue;
                const auto old=i ? at(i-1,j) : at(0,j-1);
                auto next=at(i,j);
                for (int t=0;t<=i+j;++t)
                    next[t]=(i ? pa : pb)*old[t]+(t ? old[t-1]/(2*p) : 0.)+(t+1)*old[t+1];
            }
        }
    };

    // The energy ERI routine crops intermediate shell ranges. Keep all powers
    // here so lowering and mixed second derivatives use the same radial table.
    struct Quartet {
        Axis ab[3], cd[3];
        int n;
        std::vector<double> radial;
        double factor;
        GaussianIntegrals::BoysFunctions boys;
        void init(const std::array<const Primitive*,4>& g, int order, unsigned origin)
        {
            const auto& a=*g[0]; const auto& b=*g[1];
            const auto& c=*g[2]; const auto& d=*g[3];
            const double p=a.alpha+b.alpha, q=c.alpha+d.alpha, rho=p*q/(p+q);
            const V u=a.center-b.center, v=c.center-d.center;
            const V pa=u*(-b.alpha/p), pb=u*(a.alpha/p);
            const V qc=v*(-d.alpha/q), qd=v*(c.alpha/q);
            const V diff=(a.center-c.center)+(pa-qc);
            factor=2*std::pow(M_PI,2.5)/(p*q*std::sqrt(p+q))*
                std::exp(-a.alpha*b.alpha/p*(u*u)-c.alpha*d.alpha/q*(v*v));
            int L=order;
            for(const auto orbital:g) L+=orbital->angularMomentum.AngularMomentum();
            if (L>32) throw std::length_error("ERI derivative order exceeds workspace");
            for(int i=0;i<3;++i) {
                auto limit=[&](const Primitive& f) {
                    return f.angularMomentum.N(i)+(f.centerID==origin ? 0 : order);
                };
                ab[i].init(limit(a),limit(b),component(pa,i),component(pb,i),p);
                cd[i].init(limit(c),limit(d),component(qc,i),component(qd,i),q);
            }
            n=L+1;
            radial.resize(n*n*n);
            // Distinct primitive quartets can have O(N^4) distinct arguments.
            // Retain a single reusable buffer instead of caching every table.
            boys.GenerateBoysFunctions(L,rho*(diff*diff));
            // Descending Cartesian order leaves each lower power at order m+1.
            for(int m=L;m>=0;--m) {
                for(int x=L-m;x>=0;--x) for(int y=L-m-x;y>=0;--y)
                    for(int z=L-m-x-y;z>=0;--z) {
                        if (!x && !y && !z) continue;
                        int index=(x*n+y)*n+z;
                        int stride=x ? n*n : (y ? n : 1);
                        int t=x ? x : (y ? y : z);
                        double delta=x ? diff.X : (y ? diff.Y : diff.Z);
                        radial[index]=delta*radial[index-stride]+
                            (t>1 ? (t-1)*radial[index-2*stride] : 0.);
                    }
                radial[0]=std::pow(-2*rho,m)*boys.functions[m];
            }
        }
        double operator()(const std::array<Q,4>& l)
        {
            double e[3][33];
            int extent[3];
            for(int s=0;s<3;++s) {
                const int a=l[0].N(s), b=l[1].N(s), c=l[2].N(s), d=l[3].N(s);
                auto x=ab[s].at(a,b), y=cd[s].at(c,d);
                extent[s]=a+b+c+d;
                std::fill_n(e[s],extent[s]+1,0.);
                for(int i=0;i<=a+b;++i) for(int j=0;j<=c+d;++j)
                    e[s][i+j]+=x[i]*(j%2 ? -y[j] : y[j]);
            }
            double sum=0.;
            for(int x=0;x<=extent[0];++x) for(int y=0;y<=extent[1];++y) {
                double temp=0.;
                for(int z=0;z<=extent[2];++z) temp+=e[2][z]*radial[(x*n+y)*n+z];
                sum+=e[0][x]*e[1][y]*temp;
            }
            return factor*sum;
        }
    };
}

BasisDerivatives::BasisDerivatives(const Systems::Molecule& m)
    : mol(m), dimension(int(3*m.atoms.size()))
{
    for(size_t a=0;a<m.atoms.size();++a) {
        const auto& center=m.atoms[a].position;
        if (!std::isfinite(center.X) || !std::isfinite(center.Y) || !std::isfinite(center.Z))
            throw std::invalid_argument("Nonfinite nuclear position");
        for(const auto& shell:m.atoms[a].shells)
            for(const auto& o:shell.basisFunctions) {
                if (o.centerID!=a || !(o.center==center) || o.gaussianOrbitals.empty())
                    throw std::invalid_argument("Initialize molecular centers and IDs before derivatives");
                // The derivative kernels scatter directly through primitive
                // center IDs, independently of the contracted orbital ID.
                for (const auto& g:o.gaussianOrbitals) {
                    const Q& x=g.angularMomentum;
                    const Q& y=o.angularMomentum;
                    if (g.centerID!=a || !(g.center==center) || x.l!=y.l || x.m!=y.m || x.n!=y.n ||
                        !(g.alpha>0.) || !std::isfinite(g.alpha) || !std::isfinite(weight(g)) ||
                        !(g.normalizationFactor>0.))
                        throw std::invalid_argument("Inconsistent primitive in derivative basis");
                }
                ao.push_back(&o);
            }
    }
}

double BasisDerivatives::coulomb(int mu,int nu,int atom,int left,int right)
{
    if (left < -1 || left>2 || right < -1 || right>2)
        throw std::invalid_argument("Invalid Coulomb derivative axis");
    auto& center=mol.atoms.at(atom).position;
    GaussianIntegrals::GaussianNuclear Vn;
    double sum=0.;
    for(auto& a:ao.at(mu)->gaussianOrbitals) for(auto& b:ao.at(nu)->gaussianOrbitals) {
        Q x=a.angularMomentum, y=b.angularMomentum;
        Vn.Reset(&scratch,a.alpha,b.alpha,center,a.center,b.center,
            x.AngularMomentum()+(left>=0),y.AngularMomentum()+(right>=0));
        sum+=weight(a)*weight(b)*shift(x,a.alpha,left,[&] {
            return shift(y,b.alpha,right,[&] { return Vn(x,y); });
        });
    }
    return sum;
}

double BasisDerivatives::laplacian(int mu,int nu)
{
    double sum=0.;
    for(auto& a:ao.at(mu)->gaussianOrbitals) for(auto& b:ao.at(nu)->gaussianOrbitals) {
        Q x=a.angularMomentum,y=b.angularMomentum;
        GaussianIntegrals::GaussianMoment S(a.alpha,b.alpha,a.center,b.center,extend(x,2),extend(y,2));
        for (int i=0;i<3;++i) for(int j=0;j<3;++j) {
            const auto ket=[&] { return shift(y,b.alpha,j,[&] {
                return shift(y,b.alpha,j,[&] { return S.getOverlap(x,y); });
            }); };
            sum+=weight(a)*weight(b)*shift(x,a.alpha,i,[&] { return shift(x,a.alpha,i,ket); });
        }
    }
    return sum;
}

Pair BasisDerivatives::pair(int mu,int nu,bool twice)
{
    Pair result(dimension,twice);
    const int order=twice ? 2 : 1;
    GaussianIntegrals::GaussianNuclear Vn;
    for(auto& a:ao.at(mu)->gaussianOrbitals) for(auto& b:ao.at(nu)->gaussianOrbitals) {
        const double w=weight(a)*weight(b);
        const std::array<const Primitive*,2> g{&a,&b};
        Q x=extend(a.angularMomentum,order),y=extend(b.angularMomentum,order);
        // GaussianMoment crops its work arrays. Kinetic reads one power
        // beyond the largest actual derivative on both sides.
        GaussianIntegrals::GaussianMoment S(a.alpha,b.alpha,a.center,b.center,extend(x,1),extend(y,1));
        GaussianIntegrals::GaussianKinetic T(&a,&b,&S);
        T.Reset(a.alpha,b.alpha,x,y);
        accumulate(result.overlap,w,g,a.centerID,[&](const auto& q) { return S.getOverlap(q[0],q[1]); });
        accumulate(result.core,w,g,a.centerID,[&](const auto& q) { return T.getKinetic(q[0],q[1]); });
        std::array<Q,2> q{a.angularMomentum,b.angularMomentum};
        // A common displacement changes <a|r|b> by the overlap times
        // that displacement. Only the relative motion needs shifted powers.
        result.position.block<3,3>(0,3*a.centerID).diagonal().array()+=w*S.getOverlap(q[0],q[1]);
        if (a.centerID!=b.centerID)
            for(int axis=0;axis<3;++axis) for(int baxis=0;baxis<3;++baxis) {
                const double val=w*shift(q[1],b.alpha,axis,[&] {
                    return S.getMoment(q[0],q[1],baxis==0,baxis==1,baxis==2);
                });
                result.position(baxis,3*b.centerID+axis)+=val;
                result.position(baxis,3*a.centerID+axis)-=val;
            }
        for(int c=0;c<int(mol.atoms.size());++c) {
            const auto& atom=mol.atoms[c];
            Vn.Reset(&scratch,a.alpha,b.alpha,atom.position,a.center,b.center,
                a.angularMomentum.AngularMomentum()+order,b.angularMomentum.AngularMomentum()+order);
            accumulate(result.core,-w*atom.Z,g,c,[&](const auto& l) { return Vn(l[0],l[1]); });
        }
    }
    return result;
}

Integral BasisDerivatives::eri(int i,int j,int k,int l,bool twice)
{
    Integral result(dimension,twice);
    Quartet quartet;
    const unsigned centers[]={ao.at(i)->centerID,ao.at(j)->centerID,ao.at(k)->centerID,ao.at(l)->centerID};
    unsigned origin=centers[0];
    int repeated=0;
    for (unsigned center:centers) {
        const int count=int(std::count(std::begin(centers),std::end(centers),center));
        if (count>repeated) { origin=center; repeated=count; }
    }
    for(auto& a:ao.at(i)->gaussianOrbitals) for(auto& b:ao.at(j)->gaussianOrbitals)
        for(auto& c:ao.at(k)->gaussianOrbitals) for(auto& d:ao.at(l)->gaussianOrbitals) {
            const std::array<const Primitive*,4> g{&a,&b,&c,&d};
            quartet.init(g,repeated==4 ? 0 : (twice ? 2 : 1),origin);
            accumulate(result,weight(a)*weight(b)*weight(c)*weight(d),g,origin,
                [&](const auto& q){ return quartet(q); });
        }
    return result;
}

Integral BasisDerivatives::repulsion(bool twice) const
{
    Integral result(dimension,twice);
    for(int a=0;a<int(mol.atoms.size());++a) for(int b=0;b<a;++b) {
        const auto v=mol.atoms[a].position-mol.atoms[b].position;
        const Eigen::Vector3d r(v.X,v.Y,v.Z);
        const double d=r.norm();
        if (!(d>0.)) throw std::invalid_argument("Coincident nuclei");
        const double w=double(mol.atoms[a].Z)*mol.atoms[b].Z/d;
        result.value+=w;
        for(int i:{a,b}) {
            result.first.segment<3>(3*i)+=(i==a ? -w : w)*r/(d*d);
            if(twice) for(int j:{a,b})
                result.second.block<3,3>(3*i,3*j)+=(i==j ? w : -w)/(d*d)*
                    (3*r*r.transpose()/(d*d)-Eigen::Matrix3d::Identity());
        }
    }
    return result;
}
}
