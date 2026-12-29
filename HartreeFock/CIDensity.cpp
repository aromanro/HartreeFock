#include "CIDetail.h"
#include "HartreeFockAlgorithm.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace HartreeFock {
    using namespace CI;

    // S^2 = Ms^2 + N/2 - sum(pq) Ealpha(p,q) Ebeta(q,p).
    // Both substitutions are within a spin string, including diagonal occupations.
    MatrixXd CI::spinAction(const Space& s, const Eigen::Ref<const MatrixXd>& x)
    {
        const double a=double(s.alpha.occ.front().size()), b=double(s.beta.occ.front().size());
        MatrixXd y=(.25*(a-b)*(a-b)+.5*(a+b))*x;
        if (!a || !b) return y;
        std::vector<const Link*> lookup(s.k*s.k,nullptr);
        for (Index j=0;j<s.cols;++j) {
            check(s.stop);
            for (const auto& beta : s.beta.links[j]) lookup[beta.q*s.k+beta.p]=&beta;
            for (Index i=0;i<s.rows;++i)
                for (const auto& alpha : s.alpha.links[i]) {
                    const auto* beta=lookup[alpha.p*s.k+alpha.q];
                    if (beta)
                        y.row(alpha.target+s.rows*beta->target)-=
                            double(alpha.sign*beta->sign)*x.row(i+s.rows*j);
                }
            for (const auto& beta : s.beta.links[j]) lookup[beta.q*s.k+beta.p]=nullptr;
        }
        return y;
    }

    CIDensity CI::densities(const Space& s, const Eigen::Ref<const VectorXd>& bra,
        const Eigen::Ref<const VectorXd>& ket, bool two)
    {
        const int k=s.k, pairs=k*k;
        CIDensity dm;
        dm.one=MatrixXd::Zero(k,k);
        // Accumulate T(q,p,bra) * T(r,s,ket) over bounded intermediate tiles.
        constexpr Index tile=64;
        MatrixXd left, right;
        if (two) {
            dm.pair=MatrixXd::Zero(pairs,pairs);
            left.resize(pairs,tile);
            right.resize(pairs,tile);
        }
        for (Index base=0;base<s.dim;base+=tile) {
            check(s.stop);
            const Index n=(std::min)(tile,s.dim-base);
            if (two) {
                left.setZero();
                right.setZero();
            }
            for (Index i=0;i<n;++i) {
                const Index d=base+i;
                s.eachLink(d,[&](int p,int q,Index e,int sign) {
                    dm.one(p,q)+=sign*bra[e]*ket[d];
                    if (two) {
                        left(p*k+q,i)+=sign*bra[e];
                        right(q*k+p,i)+=sign*ket[e];
                    }
                });
            }
            if (two) dm.pair.noalias()+=left.leftCols(n)*right.leftCols(n).transpose();
        }
        if (two)
            for (int p=0;p<k;++p) for (int q=0;q<k;++q) for (int r=0;r<k;++r)
                dm.pair(p*k+q,q*k+r)-=dm.one(p,r);
        return dm;
    }

    std::size_t CI::densityWorkspace(const ActiveSpace& s,bool two)
    {
        if (s.active.size()>46340) throw std::length_error("CI pair index range exceeded");
        const int k=static_cast<int>(s.active.size());
        CIDimension(k,s.nAlpha,s.nBeta);
        double bytes=8.*k*k;
        if (two) bytes+=8.*(std::pow(double(k),4)+128.*k*k);
        for (int count : {s.nAlpha,s.nBeta})
            bytes+=double(choose(k,count))*(128.+4.*count+sizeof(Link)*double(count)*(k-count+1));
        return checkedBytes(bytes,(std::numeric_limits<std::size_t>::max)());
    }

    CIDensity ComputeCIDensity(const CIResult& result,int bra,int ket,bool two,Stop cancel)
    {
        check(cancel);
        const auto& s=result.space;
        const int k=static_cast<int>(s.active.size());
        const auto& c=result.coefficients;
        if (bra<0 || ket<0 || bra>=c.cols() || ket>=c.cols() ||
            static_cast<std::size_t>(c.rows())!=CIDimension(k,s.nAlpha,s.nBeta))
            throw std::invalid_argument("Invalid CI state or density dimensions");
        checkedBytes(double(densityWorkspace(s,two)),CIWorkspaceLimit({}));
        return densities(Space(s,cancel),c.col(bra),c.col(ket),two);
    }

    namespace {
        struct Dipoles {
            MatrixXd r[3];
            Dipoles(const HartreeFockAlgorithm& hf,const CIResult& sol) {
                const auto& a=sol.space.active;
                if (sol.orbitalsAO.rows()!=hf.numberOfOrbitals || sol.orbitalsAO.cols()!=hf.numberOfOrbitals)
                    throw std::invalid_argument("Missing CI dipole orbitals");
                MatrixXd c(hf.numberOfOrbitals,a.size());
                for (std::size_t u=0;u<a.size();++u) {
                    if (a[u]<0 || a[u]>=c.rows()) throw std::invalid_argument("Invalid CI orbital map");
                    c.col(u)=sol.orbitalsAO.col(a[u]);
                }
                const auto& m=hf.GetMomentMatrix();
                const MatrixXd* axes[]={&m.matrix,&m.matrixY,&m.matrixZ};
                for (int i=0;i<3;++i) r[i]=-c.transpose()*(*axes[i])*c;
            }
            Spectral::ElectronicTransition line(const VectorXd& energies,int i,int j,const MatrixXd& one) const {
                Spectral::ElectronicTransition tr;
                tr.energy=energies[j]-energies[i];
                if (!(tr.energy>1.e-10)) throw std::invalid_argument("CI transition requires a positive gap");
                tr.lowerState=i;
                tr.upperState=j;
                auto moment=[&](int axis) {return (r[axis].array()*one.array()).sum();};
                tr.transitionDipole={moment(0),moment(1),moment(2)};
                if (!std::isfinite(tr.getOscillatorStrength()))
                    throw std::runtime_error("Non-finite CI oscillator strength");
                return tr;
            }
        };
    }

    Spectral::ElectronicTransition CITransition(const HartreeFockAlgorithm& hf,
        const CIResult& sol,int i,int j)
    {
        if (sol.totalHartree.size()!=sol.coefficients.cols())
            throw std::invalid_argument("Invalid CI state count");
        check(&hf.terminate);
        const auto* mol=hf.integralsRepository.getMolecule();
        const auto& nuclei=sol.spectrum.reference.geometry;
        if (!mol || nuclei.size()!=mol->atoms.size())
            throw std::invalid_argument("CI transition requires the original molecule");
        for (std::size_t a=0;a<nuclei.size();++a) {
            const auto& pos=mol->atoms[a].position;
            const auto& before=nuclei[a].positionBohr;
            if (nuclei[a].Z!=mol->atoms[a].Z || pos.X!=before.X || pos.Y!=before.Y || pos.Z!=before.Z)
                throw std::invalid_argument("CI transition requires the original geometry");
        }
        const auto dm=ComputeCIDensity(sol,i,j,false,&hf.terminate);
        return Dipoles(hf,sol).line(sol.totalHartree,i,j,dm.one);
    }

    std::vector<Spectral::ElectronicTransition> CI::transitions(const HartreeFockAlgorithm& hf,
        const CIResult& sol,const VectorXd& energies,int lower)
    {
        if (lower<0 || lower>=energies.size() || energies.size()>sol.coefficients.cols())
            throw std::invalid_argument("Invalid CI transition window");
        std::vector<Spectral::ElectronicTransition> lines;
        const Dipoles dipoles(hf,sol);
        const Space space(sol.space,&hf.terminate);
        const auto& x=sol.coefficients;
        for (int j=0;j<energies.size();++j) {
            if (energies[j]-energies[lower]<=1.e-10) continue;
            const auto one=densities(space,x.col(lower),x.col(j),false).one;
            lines.push_back(dipoles.line(energies,lower,j,one));
        }
        return lines;
    }

    void CI::properties(const HartreeFockAlgorithm& hf,CIResult& sol)
    {
        sol.spectrum.transitions=transitions(hf,sol,sol.totalHartree,0);
    }
}
