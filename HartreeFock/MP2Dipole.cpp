#include "MP2Dipole.h"
#include "MP2DipoleDetail.h"
#include "HFDerivatives.h"
#include "SpinOrbitalMP2.h"
#include <algorithm>
#include <utility>

namespace HartreeFock {
namespace {
    using M=Eigen::MatrixXd;
    using SpinPair=std::array<M,2>;

    void check(const HartreeFockAlgorithm& hf) {
        if (hf.terminate) throw std::runtime_error("MP2 dipole calculation cancelled");
    }

    int channel(const SpinOrbital& p) { return p.spin==Spin::Alpha ? 0 : 1; }

    // Differentiate the stationary MP2 functional (2 t.g - t.Dt)/4.
    // g contains antisymmetrized integrals and D is the occupied minus
    // virtual Fock sum. Keeping the full oo and vv blocks of dF avoids
    // divisions by energy differences within degenerate subspaces.
    void derivatives(const HartreeFockAlgorithm& hf,SpinOrbitalMP2& mp2,
                     SpinPair& density,SpinPair& gradient)
    {
        const auto& space=mp2.space();
        const auto& t=mp2.amplitudes();
        auto& eri=mp2.integrals();
        const int no=space.numberOfOccupied(),nv=space.numberOfVirtual();

        // The CPHF solver orders orbitals separately for each spin, using
        // the occupation masks even when occupied MOs are not contiguous.
        std::vector<int> occ(no),virt(nv);
        int o[2]={},v[2]={};
        for (int i=0;i<no;++i) occ[i]=o[channel(space.occupied(i))]++;
        for (int a=0;a<nv;++a) virt[a]=v[channel(space.virtualOrbital(a))]++;
        for (int s=0;s<2;++s) {
            density[s].setZero(hf.numberOfOrbitals,hf.numberOfOrbitals);
            gradient[s].setZero(v[s],o[s]);
        }

        for (int i=0;i<no;++i) for (int j=0;j<no;++j) {
            const auto& I=space.occupied(i);
            const auto& J=space.occupied(j);
            const int si=channel(I);
            for (int a=0;a<nv;++a) {
                check(hf);
                const auto& A=space.virtualOrbital(a);
                const int sa=channel(A);
                for (int b=0;b<nv;++b) {
                    const double amplitude=t(i,j,a,b);
                    if (amplitude==0.) continue;
                    const auto& B=space.virtualOrbital(b);

                    // The symmetry of t gives equal contributions from
                    // both occupied indices and both virtual indices.
                    // For a rotation K, dCo=Cv K and dCv=-Co K^T.
                    for (int k=0;k<no;++k) {
                        const auto& K=space.occupied(k);
                        if (K.spin==I.spin)
                            density[si](I.mo,K.mo)-=.5*amplitude*t(k,j,a,b);
                        if (K.spin==A.spin)
                            gradient[sa](virt[a],occ[k])-=amplitude*eri.antisymmetrized(I,J,K,B);
                    }
                    for (int c=0;c<nv;++c) {
                        const auto& C=space.virtualOrbital(c);
                        if (C.spin==A.spin)
                            density[sa](A.mo,C.mo)+=.5*amplitude*t(i,j,c,b);
                        if (C.spin==I.spin)
                            gradient[si](virt[c],occ[i])+=amplitude*eri.antisymmetrized(C,J,A,B);
                    }
                }
            }
        }
    }

    // Closed shell, with occupied MOs first. Store (mu nu|p i) for one
    // occupied i and arbitrary p. This supplies all integrals in the MP2
    // derivatives and A+B, including (ab|ij), without a four-virtual block.
    void restrictedDerivatives(RestrictedHartreeFock& hf,M& density,M& gradient,M& response)
    {
        using Eigen::Index;
        const Index n=hf.numberOfOrbitals,o=hf.nrOccupiedLevels,v=n-o;
        const double pairs=.5*n*(n+1.);
        MP2DipoleDetail::checkRestrictedWorkspace(double(n),double(o));

        const Index q=o*v;
        const auto& C=hf.C;
        const auto co=C.leftCols(o),cv=C.rightCols(v);
        const auto ao=hf.integralsRepository.GetSpatialIntegrals();
        M half(n*o,Index(pairs)),input(n,n),work(n,o);
        Index mn=0;
        for (int mu=0;mu<n;++mu) for (int nu=0;nu<=mu;++nu,++mn) {
            check(hf);
            for (int k=0;k<n;++k) for (int l=0;l<=k;++l)
                input(k,l)=input(l,k)=ao(mu,nu,k,l);
            work.noalias()=input*co;
            Eigen::Map<M> block(half.col(mn).data(),n,o);
            block.noalias()=C.transpose()*work;
            if (!block.allFinite()) throw std::runtime_error("Nonfinite MP2 half transform");
        }
        half.transposeInPlace();
        auto unpack=[&](Index j,Index p) {
            check(hf);
            const auto packed=half.col(j*n+p);
            Index k=0;
            for (Index mu=0;mu<n;++mu) for (Index nu=0;nu<=mu;++nu)
                input(mu,nu)=input(nu,mu)=packed[k++];
        };

        M eri(q,q);
        for (Index jb=0;jb<q;++jb) {
            unpack(jb/v,o+jb%v);
            work.noalias()=input*co;
            Eigen::Map<M> block(eri.col(jb).data(),v,o);
            block.noalias()=cv.transpose()*work;
            for (Index ia=0;ia<jb;++ia)
                eri(ia,jb)=eri(jb,ia)=.5*(eri(ia,jb)+eri(jb,ia));
        }
        M t(q,q);
        hf.VisitMp2Amplitudes([&](int i,int j,int a,int b,double value) {
            t(i*v+a-o,j*v+b-o)=value;
        },1.e-8,[&](int i,int a,int j,int b) {
            return eri(i*v+a-o,j*v+b-o);
        });
        check(hf);

        // A+B = gaps + 4(ia|jb) - (ib|ja) - (ab|ij).
        response.resize(q,q);
        for (Index j=0;j<o;++j) for (Index i=0;i<o;++i) {
            unpack(j,i);
            auto block=response.block(i*v,j*v,v,v);
            const auto direct=eri.block(i*v,j*v,v,v);
            block=4.*direct-direct.transpose();
            block.noalias()-=cv.transpose()*(input*cv);
            if (i==j) block.diagonal().array()+=hf.eigenvals.tail(v).array()-hf.eigenvals[i];
        }

        // For each jb, T_ai=t(ij,ab) and U_ai=2t(ij,ab)-t(ij,ba).
        // Summing spin analytically gives the same density and gradient
        // for each spin. Apply (ca|jb) to U through the AO intermediate
        // to avoid ever materializing the three-virtual integral table.
        density.setZero(n,n);
        gradient.setZero(v,o);
        M u(v,o),rotated(n,o);
        for (Index j=0;j<o;++j) for (Index b=0;b<v;++b) {
            unpack(j,o+b);
            const Eigen::Map<const M> direct(t.col(j*v+b).data(),v,o);
            u=2.*direct;
            for (Index i=0;i<o;++i)
                u.col(i)-=t.row(i*v+b).segment(j*v,v).transpose();
            density.topLeftCorner(o,o).noalias()-=u.transpose()*direct;
            density.bottomRightCorner(v,v).noalias()+=u*direct.transpose();
            work.noalias()=input*co;
            gradient.noalias()-=u*(co.transpose()*work);
            work.noalias()=cv*u;
            rotated.noalias()=input*work;
            gradient.noalias()+=cv.transpose()*rotated;
        }
        gradient*=2.;
        density=C*density*C.transpose();
    }

    template<class HF>
    Eigen::Vector3d dipole(HF& hf,const M& up,const M& down)
    {
        const SpinOrbitalSpace space(hf);
        if (hf.integralsRepository.getMolecule()->ElectricField.Length()!=0.)
            throw std::invalid_argument("Analytical MP2 dipoles require zero field");
        const double n=hf.numberOfOrbitals, pairs=n*(n+1.)/2.;
        const double ov=double(space.numberOfOccupied())*space.numberOfVirtual();
        // Packed MO integral blocks, temporary half transformation and t.
        const double peak=sizeof(double)*(ov*ov+(&up==&down ? 1.5 : 3.)*pairs*pairs);
        if (peak>1024.*1024*1024)
            throw std::length_error("MP2 dipole workspace exceeds 1 GiB");
        SpinPair density,gradient;
        {
            SpinOrbitalMP2 mp2(hf);
            derivatives(hf,mp2,density,gradient);
        } // release the integral cache and amplitudes before solving CPHF
        density[0]=up*density[0]*up.transpose();
        density[1]=down*density[1]*down.transpose();
        return RelaxedDipole(hf,density,gradient);
    }
}

void MP2DipoleDetail::checkRestrictedWorkspace(double n,double o)
{
    const double table=.5*n*(n+1.)*n*o,ov=o*(n-o);
    // The transpose needs a second half table. Later the table coexists
    // with (ia|jb), spatial amplitudes, A+B and small AO work matrices.
    const double peak=(std::max)(2.*table,table+3.*ov*ov)+16.*n*n;
    if (sizeof(double)*peak>1024.*1024*1024)
        throw std::length_error("Relaxed MP2 density workspace exceeds 1 GiB");
}

Eigen::Vector3d MP2DipoleDetail::selectiveDipole(RestrictedHartreeFock& hf,M* densityCorrection)
{
    const SpinOrbitalSpace space(hf);
    const int n=hf.numberOfOrbitals;
    if (hf.integralsRepository.getMolecule()->ElectricField.Length()!=0. ||
        hf.integralsRepository.getMolecule()->CountNumberOfContractedGaussians()!=unsigned(n) ||
        hf.C.rows()!=n || hf.C.cols()!=n || !hf.C.allFinite() ||
        !space.numberOfOccupied() || !space.numberOfVirtual() || hf.occupied.size()!=hf.nrOccupiedLevels)
        throw std::invalid_argument("Invalid restricted MP2 dipole reference");
    M density,gradient,response;
    restrictedDerivatives(hf,density,gradient,response);
    return relax(hf,{density,density},{gradient,gradient},std::move(response),densityCorrection);
}

Eigen::Vector3d AnalyticalMP2Dipole(HartreeFockAlgorithm& hf)
{
    if (auto* r=dynamic_cast<RestrictedHartreeFock*>(&hf)) {
        if (r->numberOfOrbitals>=96 && r->occupied.size()==r->nrOccupiedLevels &&
            r->nrOccupiedLevels && r->nrOccupiedLevels<unsigned(r->numberOfOrbitals))
            return MP2DipoleDetail::selectiveDipole(*r);
        return dipole(*r,r->C,r->C);
    }
    if (auto* u=dynamic_cast<UnrestrictedHartreeFock*>(&hf)) return dipole(*u,u->Cplus,u->Cminus);
    throw std::invalid_argument("Unsupported HF reference for an MP2 dipole");
}
}
