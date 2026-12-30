#include "SpinOrbitalCCSD.h"
#include "CCTriples.h"

#include <list>
#include "DIIS.h"
#include <cmath>
#include <stdexcept>

namespace HartreeFock {

    SpinOrbitalCCSD::SpinOrbitalCCSD(RestrictedHartreeFock& hf) : basis(hf), equations(basis) {}
    SpinOrbitalCCSD::SpinOrbitalCCSD(RestrictedHartreeFock& hf, unsigned workspaceMiB)
        : basis(hf,workspaceMiB), equations(basis) {}
    SpinOrbitalCCSD::SpinOrbitalCCSD(UnrestrictedHartreeFock& hf) : basis(hf), equations(basis) {}

    double SpinOrbitalCCSD::solve()
    {
        converged = false;
        basis.check();
        t.setZero(basis.size());
        iteration = 0;
        norm = 0.;
        if (!basis.size()) {
            converged = true;
            return 0.;
        }

        // Canonical MP2 starting amplitudes, in independent determinant coordinates.
        for (int k = basis.singles; k < basis.size(); ++k) {
            const auto [i, a, j, b] = basis.states[k];
            t[k] = -basis.g(i, j, basis.o + a, basis.o + b) / basis.gaps[k];
        }

        DIIS<Eigen::VectorXd, 8, 2> diis;
        double previous = 0.;
        while (iteration < 100) {
            ++iteration;
            const auto residual = equations.evaluate(t);
            const double energy = equations.energy();
            norm = residual.norm();
            if (!std::isfinite(energy) || !std::isfinite(norm) || norm > 1.e5)
                throw std::runtime_error("CCSD iterations diverged");
            if (norm < 1.e-9 && std::abs(energy - previous) < 1.e-10) {
                converged = true;
                return energy;
            }
            previous = energy;
            t -= residual.cwiseQuotient(basis.gaps);
            // Common scale keeps tiny residual inner products above the QR
            // threshold relative to the unit constraint in the DIIS equations.
            if (diis.AddValueAndError(t, 1.e4 * residual)) diis.Estimate(t);
        }
        throw std::runtime_error("CCSD did not converge in 100 iterations");
    }

    namespace {
        // Same M(G,T2) and V*T1 as CCTriples.h. Group the virtual pairs
        // by spin, then contract all (ab,c) for one occupied triple at a
        // time. This replaces repeated signed lookups in the inner sums
        // without ever allocating an occupied x virtual triples tensor.
        double blockedTriples(const EOM::Space& s,const Eigen::VectorXd& t)
        {
            using namespace EOM::triples_detail;
            using Matrix=Eigen::MatrixXd;
            const int o=s.o,v=s.v;
            const auto idx=[](int a,int b) { return b*(b-1)/2+a; };
            std::array<std::vector<int>,2> occ,virt;
            std::array<std::vector<std::pair<int,int>>,3> ab;
            std::vector<int> pairRow(pairs(v)),singleCol(v);
            for(int i=0;i<o;++i) occ[s.alpha(i)].push_back(i);
            for(int a=0;a<v;++a) {
                const int spin=s.alpha(o+a);
                singleCol[a]=int(virt[spin].size());
                virt[spin].push_back(a);
                for(int b=a+1;b<v;++b) {
                    auto& block=ab[spin+s.alpha(o+b)];
                    pairRow[idx(a,b)]=int(block.size());
                    block.emplace_back(a,b);
                }
            }
            // A contracted e or m has spin x. Its counterpart c must
            // have spin alpha(i)+alpha(j)-x and ab has alpha(k)+x.
            std::vector<std::array<Matrix,2>> left(o),right(pairs(o));
            for(int x=0;x<2;++x) {
                const int n=int(occ[x].size()+virt[x].size());
                for(int k=0;k<o;++k) {
                    s.check();
                    const auto& block=ab[s.alpha(k)+x];
                    auto& L=left[k][x];
                    L.resize(n,block.size());
                    int col=0;
                    for(auto [a,b]:block) {
                        int row=0;
                        for(int e:virt[x]) L(row++,col)=s.g(o+a,o+b,k,o+e);
                        for(int m:occ[x]) L(row++,col)=-get(t,s.twice(m,k,a,b));
                        ++col;
                    }
                }
                for(int i=0;i<o;++i) for(int j=i+1;j<o;++j) {
                    const int y=s.alpha(i)+s.alpha(j)-x;
                    if(y<0 || y>1) continue;
                    auto& R=right[idx(i,j)][x];
                    R.resize(n,virt[y].size());
                    int col=0;
                    for(int c:virt[y]) {
                        int row=0;
                        for(int e:virt[x]) R(row++,col)=get(t,s.twice(i,j,e,c));
                        for(int m:occ[x]) R(row++,col)=s.g(o+c,m,i,j);
                        ++col;
                    }
                }
            }
            std::array<Matrix,3> M,D;
            double correction=0.;
            for(int i=0;i<o;++i) for(int j=i+1;j<o;++j) for(int k=j+1;k<o;++k) {
                s.check();
                const int spin=s.alpha(i)+s.alpha(j)+s.alpha(k);
                const double occupied=s.eps(i)+s.eps(j)+s.eps(k);
                const auto holes=split(i,j,k);
                for(int p=0;p<3;++p) {
                    const int y=spin-p;
                    if(y<0 || y>1) continue;
                    M[p].setZero(ab[p].size(),virt[y].size());
                    D[p].setZero(ab[p].size(),virt[y].size());
                    for(const auto& h:holes) {
                        const int x=p-s.alpha(h.k);
                        if(x==0 || x==1)
                            M[p].noalias()+=h.sign*left[h.k][x].transpose()*right[idx(h.i,h.j)][x];
                        if(s.alpha(h.k)!=y) continue;
                        VectorXd g(ab[p].size()),u(virt[y].size());
                        int r=0;
                        for(auto [a,b]:ab[p]) g[r++]=h.sign*s.g(h.i,h.j,o+a,o+b);
                        r=0;
                        for(int c:virt[y]) u[r++]=get(t,s.single(h.k,c));
                        D[p].noalias()+=g*u.transpose();
                    }
                }
                for(int a=0;a<v;++a) for(int b=a+1;b<v;++b) for(int c=b+1;c<v;++c) {
                    if(spin!=s.alpha(o+a)+s.alpha(o+b)+s.alpha(o+c)) continue;
                    const double gap=s.eps(o+a)+s.eps(o+b)+s.eps(o+c)-occupied;
                    if(!std::isfinite(gap) || gap<1.e-10)
                        throw std::runtime_error("Invalid CCSD(T) triples denominator");
                    double m=0.,d=0.;
                    for(const auto& q:split(a,b,c)) {
                        const int p=spin-s.alpha(o+q.k);
                        const int row=pairRow[idx(q.i,q.j)],col=singleCol[q.k];
                        m+=q.sign*M[p](row,col);
                        d+=q.sign*D[p](row,col);
                    }
                    correction-=m*(m+d)/gap;
                }
            }
            s.check();
            if(!std::isfinite(correction)) throw std::runtime_error("Invalid CCSD(T) correction");
            return correction;
        }
    }

    double SpinOrbitalCCSD::triplesCorrection() const
    {
        using namespace EOM::triples_detail;
        basis.check();
        if (!converged) throw std::logic_error("CCSD(T) requires converged CCSD amplitudes");
        if (basis.o < 3 || basis.v < 3) return 0.;
        if (basis.useSpinBlocks()) return blockedTriples(basis,t);

        // Canonical spin-orbital CCSD(T), as in RestrictedCCSD::TEnergy.
        // Each determinant occurs once, absorbing the 1/(3!)^2 factor.
        // The gap is virtual minus occupied, hence the minus sign.
        double correction = 0.;
        forTriples(basis, [&](const Splits& holes, const Splits& particles, double gap) {
            if (!std::isfinite(gap) || gap < 1.e-10)
                throw std::runtime_error("Invalid CCSD(T) triples denominator");
            const double connected = connectedMoment(basis, t, holes, particles);
            if (connected == 0.) return;
            double disconnected = 0.;
            for (const auto& h : holes)
                for (const auto& p : particles)
                    disconnected += singlesTerm(basis, t, h, p);
            correction -= connected * (connected + disconnected) / gap;
        });
        basis.check();
        if (!std::isfinite(correction)) throw std::runtime_error("Invalid CCSD(T) correction");
        return correction;
    }

}
