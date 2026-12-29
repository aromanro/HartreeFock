#include "MRPT2Space.h"
#include <algorithm>
#include <cmath>

namespace HartreeFock::PT {
    int Pattern::type() const {
        constexpr int classes[3][3]={{-1,2,5},{0,3,6},{1,4,7}};
        return classes[holes.size()][particles.size()];
    }
    double Pattern::offset(const Integrals& a) const {
        double z=0.;
        for (int p : particles) z+=a.f(p,p);
        for (int i : holes) z-=a.f(i,i);
        return z;
    }
    void patterns(const Integrals& a, const std::function<void(const Pattern&)>& visit)
    {
        auto multisets=[](int start,int end,auto emit) {
            emit(Occ{});
            for (int i=start;i<end;++i) {
                emit(Occ{i});
                for (int j=i;j<end;++j) emit(Occ{i,j});
            }
        };
        multisets(a.frozen,a.inactive,[&](const Occ& h) {
            multisets(a.inactive+a.k,a.m,[&](const Occ& p) {
                if (!h.empty() || !p.empty()) visit({h,p});
            });
        });
    }

    std::vector<Sector> sectors(const Pattern& key, const Integrals& a, const ActiveSpace& s)
    {
        auto assignments=[&](const Occ& orbitals,auto emit) {
            for (int mask=0;mask<(1<<orbitals.size());++mask) {
                Occ slots=orbitals;
                int alphas=0;
                for (std::size_t i=0;i<slots.size();++i)
                    if (mask & (1<<i)) slots[i]+=a.m;
                    else ++alphas;
                // Two electrons in the same spatial orbital have one allowed spin pair.
                if (slots.size()==2 && orbitals[0]==orbitals[1] && slots[0]>=slots[1]) continue;
                emit(slots,alphas);
            }
        };
        std::vector<Sector> result;
        Index pos=0;
        assignments(key.holes,[&](const Occ& h,int ha) {
            assignments(key.particles,[&](const Occ& p,int pa) {
                const int na=s.nAlpha+ha-pa;
                const int nb=s.nBeta+int(h.size())-ha-int(p.size())+pa;
                if (na<0 || nb<0 || na>a.k || nb>a.k) return;
                const Index n=CIDimension(a.k,na,nb);
                result.push_back({h,p,na,nb,pos,n});
                pos+=n;
            });
        });
        return result;
    }

    Occ embed(const Integrals& a,const Occ& active,const Sector& outside)
    {
        Occ full;
        for (int spin : {0,a.m}) for (int i=0;i<a.inactive;++i)
            if (std::find(outside.holes.begin(),outside.holes.end(),i+spin)==outside.holes.end())
                full.push_back(i+spin);
        for (int t : active) full.push_back(a.inactive+t%a.k+(t/a.k)*a.m);
        full.insert(full.end(),outside.particles.begin(),outside.particles.end());
        std::sort(full.begin(),full.end());
        return full;
    }

    Index rank(const Occ& d,int m,Index alphaCount)
    {
        int na=0,nb=0;
        Index index=0;
        for (int t : d)
            if (t<m) index+=CI::choose(t,++na);
            else index+=alphaCount*CI::choose(t-m,++nb);
        return index;
    }

    Reference reference(const Integrals& a,const CI::Space& parent,const VectorXd& root,
        double energy,double nuclear,bool compareDense)
    {
        CIIntegrals full;
        full.core=nuclear;
        full.h=a.h;
        const int m=a.m;
        full.eri.resize(m*m,m*m);
        for (int p=0;p<m;++p) {
            CI::check(parent.stop);
            for (int q=0;q<m;++q) for (int r=0;r<m;++r) for (int s=0;s<m;++s)
                full.eri(p*m+q,r*m+s)=a.eri(p,q,r,s);
        }
        CI::Space all(CI::allActive(m,a.inactive+int(parent.alpha.occ.front().size()),
            a.inactive+int(parent.beta.occ.front().size())),parent.stop);
        VectorXd x=VectorXd::Zero(all.dim);
        std::vector<Index> rows;
        // Outside slots precede or follow the complete active block of each
        // spin, so the permutation relative to active-only CI has constant phase.
        for (Index d=0;d<parent.dim;++d) {
            const Index i=rank(embed(a,parent.determinant(d)),m,all.rows);
            rows.push_back(i);
            x[i]=root[d];
        }
        auto y=CI::Direct(full,all).apply(x);
        if (compareDense && (CI::dense(full,all)*x-y).norm()>1.e-10)
            throw std::runtime_error("PT2 full Hamiltonian mismatch");
        const double variance=(y-energy*x).squaredNorm();
        for (Index i : rows) y[i]=0.;
        if (a.frozen) for (Index i=0;i<all.dim;++i) {
            if (i%1024==0) CI::check(parent.stop);
            const auto occ=all.determinant(i);
            for (int j=0;j<a.frozen;++j)
                if (!std::binary_search(occ.begin(),occ.end(),j) ||
                    !std::binary_search(occ.begin(),occ.end(),j+m)) y[i]=0.;
        }
        return {std::move(y),variance,all.rows};
    }

    VectorXd gather(const Reference& ref,const Integrals& a,const Sector& spin,const CI::Space& space)
    {
        VectorXd x(space.dim);
        for (Index d=0;d<space.dim;++d) {
            if (d%1024==0) CI::check(space.stop);
            x[d]=ref.source[rank(embed(a,space.determinant(d),spin),a.m,ref.alphaCount)];
        }
        return x;
    }

    // Enumerate a single/double substitution with prescribed outside slots.
    // The remaining indices come from the occupied (or empty) active slots.
    template<class Emit> static void complete(const Occ& fixed,const Occ& active,int order,Emit emit)
    {
        const int need=order-int(fixed.size());
        if (need==0) emit(fixed[0],order==1 ? -1 : fixed[1]);
        if (need==1) {
            for (int i : active) {
                if (order==1) emit(i,-1);
                else emit(fixed[0],i);
            }
        }
        if (need==2) for (std::size_t i=0;i<active.size();++i)
            for (std::size_t j=0;j<i;++j) emit(active[j],active[i]);
    }

    VectorXd Problem::source(const Sector& spin,const CI::Space& target) const
    {
        if (ref.source.size()) return gather(ref,a,spin,target);
        VectorXd x=VectorXd::Zero(target.dim);
        const int m=a.m;
        auto g=[&](int p,int q,int i,int j) {
            double w=0.;
            if (p/m==i/m && q/m==j/m) w+=a.eri(p%m,i%m,q%m,j%m);
            if (p/m==j/m && q/m==i/m) w-=a.eri(p%m,j%m,q%m,i%m);
            return w;
        };
        for (Index d=0;d<parent.dim;++d) {
            if (d%64==0) CI::check(parent.stop);
            if (root[d]==0.) continue;
            const Occ state=parent.determinant(d);
            const Occ ket=embed(a,state);
            Occ occupied,empty;
            for (int t=0;t<2*a.k;++t) {
                const int slot=a.inactive+t%a.k+(t/a.k)*m;
                (std::binary_search(state.begin(),state.end(),t) ? occupied : empty).push_back(slot);
            }
            for (int order=1;order<=2;++order)
                complete(spin.holes,occupied,order,[&](int i,int j) {
                    complete(spin.particles,empty,order,[&](int p,int q) {
                        if (p/m+(order==2 ? q/m : 0)!=i/m+(order==2 ? j/m : 0)) return;
                        double value;
                        if (order==1) {
                            value=a.h(p%m,i%m);
                            for (int r : ket) if (r!=i) value+=g(p,r,i,r);
                        } else value=g(p,q,i,j);
                        if (!value) return;
                        Occ bra=ket;
                        int sign=CI::act(bra,i,false);
                        if (order==2) {
                            sign*=CI::act(bra,j,false);
                            sign*=CI::act(bra,q,true);
                        }
                        sign*=CI::act(bra,p,true);
                        Occ active;
                        for (int slot : bra) {
                            const int u=slot%m-a.inactive;
                            if (u>=0 && u<a.k) active.push_back(u+(slot/m)*a.k);
                        }
                        x[rank(active,a.k,target.rows)]+=root[d]*sign*value;
                    });
                });
        }
        return x;
    }
}
