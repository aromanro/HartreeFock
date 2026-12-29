#include "CIDetail.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <string>

namespace HartreeFock {
    using namespace CI;

    std::size_t CI::aoSignature(const HartreeFockAlgorithm& hf)
    {
        std::size_t result=0;
        for (const auto* a : {&hf.h, &hf.GetOverlapMatrix().matrix})
            for (Index i=0;i<a->size();++i)
                result ^= std::hash<double>{}(a->data()[i])+0x9e3779b9u+(result<<6)+(result>>2);
        return result;
    }

    std::size_t CI::choose(int k, int n)
    {
        if (n > k || n < 0) return 0;
        n = (std::min)(n, k-n);
        std::size_t result = 1;
        for (int j=1; j<=n; ++j) {
            const int g = std::gcd(k-n+j,j);
            result /= j/g;
            const auto num = static_cast<std::size_t>((k-n+j)/g);
            if (result > (std::numeric_limits<std::size_t>::max)()/num)
                throw std::length_error("CI string count overflow");
            result *= num;
        }
        return result;
    }

    std::size_t CIDimension(int k, int na, int nb)
    {
        if (k < 1 || na < 0 || nb < 0 || na > k || nb > k)
            throw std::invalid_argument("Invalid CI active orbital or electron counts");
        const auto a = choose(k,na), b = choose(k,nb);
        if (a > static_cast<std::size_t>((std::numeric_limits<Index>::max)())/b)
            throw std::length_error("CI determinant count overflow");
        return a*b;
    }

    std::size_t CIWorkspaceLimit(const CIRequest& request)
    {
        return request.workspaceBytes ? request.workspaceBytes :
            (sizeof(void*) == 8 ? 2048u : 384u) * std::size_t(1024*1024);
    }

    std::size_t CI::checkedBytes(double bytes, std::size_t limit)
    {
        if (!(bytes >= 0. && bytes <= static_cast<double>(limit) &&
              bytes < static_cast<double>((std::numeric_limits<Index>::max)())))
            throw std::length_error("CI workspace exceeded (estimated " +
                std::to_string(std::ceil(bytes / 1048576.)) + " MiB). Reduce roots, basis or active space.");
        return static_cast<std::size_t>(bytes);
    }

    int CI::act(std::vector<int>& occ, int p, bool create)
    {
        const auto it = std::lower_bound(occ.begin(),occ.end(),p);
        if ((it != occ.end() && *it == p) == create) return 0;
        const int phase = (it-occ.begin())%2 ? -1 : 1;
        if (create) occ.insert(it,p);
        else occ.erase(it);
        return phase;
    }

    void ValidateActiveSpace(const ActiveSpace& s, int m, int na, int nb)
    {
        if (m < 1 || s.inactive.size()+s.active.size()+s.external.size() != static_cast<std::size_t>(m))
            throw std::invalid_argument("CI orbital lists must partition the whole MO space");
        const int nc = static_cast<int>(s.inactive.size());
        if (na < nc || nb < nc || s.nAlpha != na-nc || s.nBeta != nb-nc)
            throw std::invalid_argument("Inconsistent inactive pairs and active spin populations");
        CIDimension(static_cast<int>(s.active.size()),s.nAlpha,s.nBeta);
        std::vector<char> seen(m);
        auto validate = [&](const std::vector<int>& indices) {
            for (const int p : indices) {
                if (p < 0 || p >= m || seen[p])
                    throw std::invalid_argument("Duplicate or invalid CI orbital index");
                seen[p] = 1;
            }
        };
        validate(s.inactive);
        validate(s.active);
        validate(s.external);
        std::fill(seen.begin(),seen.end(),0);
        validate(s.frozenOrbitals);
    }

    ActiveSpace CI::allActive(int m, int na, int nb)
    {
        CIDimension(m,na,nb);
        ActiveSpace s;
        s.nAlpha=na;
        s.nBeta=nb;
        s.active.resize(m);
        std::iota(s.active.begin(),s.active.end(),0);
        return s;
    }

    MatrixXd CI::startingOrbitals(const HartreeFockAlgorithm& hf, const MatrixXd& supplied)
    {
        check(&hf.terminate);
        const auto* rhf=dynamic_cast<const RestrictedHartreeFock*>(&hf);
        const auto* uhf=dynamic_cast<const UnrestrictedHartreeFock*>(&hf);
        if (!rhf && !uhf) throw std::invalid_argument("Unsupported CI reference");
        const auto& c = supplied.size() ? supplied : (rhf ? rhf->C : uhf->Cplus);
        const auto& S = hf.GetOverlapMatrix().matrix;
        const auto m=hf.numberOfOrbitals;
        if (!hf.converged || m<=0 || !std::isfinite(hf.GetTotalEnergy()) ||
            S.rows()!=m || S.cols()!=m || hf.h.rows()!=m || hf.h.cols()!=m ||
            c.rows()!=m || c.cols()!=m || !c.allFinite() ||
            !(c.transpose()*S*c).isIdentity(1.e-8))
            throw std::invalid_argument("CI requires converged, metric-orthonormal reference orbitals");
        return c;
    }

    std::size_t CI::transformWorkspace(int m,int k)
    {
        const double pairs=m*(m+1.)/2.;
        return checkedBytes(8.*(1.5*pairs*pairs+pairs+10.*m*m+std::pow(double(k),4)),
            (std::numeric_limits<std::size_t>::max)());
    }

    CIIntegrals CI::transform(const HartreeFockAlgorithm& hf, const MatrixXd& C,
        const ActiveSpace& space, std::size_t limit)
    {
        check(&hf.terminate);
        const auto* molecule=hf.integralsRepository.getMolecule();
        if (!molecule) throw std::invalid_argument("Missing CI molecular reference");
        ValidateActiveSpace(space,hf.numberOfOrbitals,molecule->alphaElectrons,molecule->betaElectrons);
        const auto& a=space.active;
        const int k=static_cast<int>(a.size());
        checkedBytes(double(transformWorkspace(hf.numberOfOrbitals,k)),limit);
        MatrixXd h=C.transpose()*hf.h*C;
        if (!h.allFinite() || !h.isApprox(h.transpose(),1.e-9))
            throw std::runtime_error("Invalid CI core Hamiltonian");
        h=(.5*(h+h.transpose())).eval();
        const auto v=hf.integralsRepository.TransformSpatialIntegrals(C);
        CIIntegrals in;
        in.core=molecule->NuclearRepulsionEnergy();
        for (int i : space.inactive) {
            in.core+=2.*h(i,i);
            for (int j : space.inactive) in.core+=2.*v(i,i,j,j)-v(i,j,j,i);
        }
        in.h.resize(k,k);
        in.eri.resize(k*k,k*k);
        for (int p=0; p<k; ++p) {
            check(&hf.terminate);
            for (int q=0; q<k; ++q) {
                double x=h(a[p],a[q]);
                for (int i : space.inactive)
                    x+=2.*v(a[p],a[q],i,i)-v(a[p],i,i,a[q]);
                in.h(p,q)=x;
                for (int r=0; r<k; ++r)
                    for (int s=0; s<k; ++s)
                        in.eri(r*k+s,p*k+q)=v(a[r],a[s],a[p],a[q]);
            }
        }
        return in;
    }
}
