#include "MP2Dipole.h"
#include "HFDerivatives.h"
#include "SpinOrbitalMP2.h"

namespace HartreeFock {
namespace {
    using M=Eigen::MatrixXd;
    using SpinPair=std::array<M,2>;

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
                if (hf.terminate) throw std::runtime_error("MP2 dipole calculation cancelled");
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

Eigen::Vector3d AnalyticalMP2Dipole(HartreeFockAlgorithm& hf)
{
    if (auto* r=dynamic_cast<RestrictedHartreeFock*>(&hf)) return dipole(*r,r->C,r->C);
    if (auto* u=dynamic_cast<UnrestrictedHartreeFock*>(&hf)) return dipole(*u,u->Cplus,u->Cminus);
    throw std::invalid_argument("Unsupported HF reference for an MP2 dipole");
}
}
