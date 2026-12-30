// Energy-only diagnostic for the pure d and f spaces in the CO2 basis files.
#pragma once
#include <limits>
#include <list>
#include "CO2Field.h"

namespace co2 {

struct SphericalEnergy {
    int cartesian, spherical;
    double rhf, mp2; // RHF total including nuclear repulsion, MP2 correlation (hartree)
    double total() const { return rhf+mp2; }
};

namespace spherical_detail {

// Each same-L contraction has one radial factor. Its angular polynomial
// is a solid harmonic iff its Laplacian vanishes. The trace maps d to a
// scalar and f to a linear polynomial. Use the normalization of the first
// primitive for its Cartesian ratios, common to every exponent in the shell.
inline MatrixXd projection(const Systems::Molecule& molecule,const MatrixXd& overlap) {
    MatrixXd t=MatrixXd::Zero(overlap.rows(),overlap.cols());
    int row=0,col=0;
    for(const auto& atom:molecule.atoms) for(const auto& shell:atom.shells) {
        const auto& ao=shell.basisFunctions;
        if(ao.empty()) throw std::invalid_argument("Empty AO shell.");
        const int l=ao.front().angularMomentum.AngularMomentum(), n=int(ao.size());
        const int count=2*l+1;
        if(l>3 || n!=(l+1)*(l+2)/2)
            throw std::invalid_argument("Spherical check expects separate S, P, D and F shells.");
        if(l<=1) t.block(row,col,n,n).setIdentity();
        else {
            MatrixXd trace=MatrixXd::Zero(n-count,n);
            for(int j=0;j<n;++j) {
                const auto& q=ao[j].angularMomentum;
                const double norm=ao[j].gaussianOrbitals.front().normalizationFactor;
                for(int k=0;k<3;++k) {
                    const int p=q.N(k);
                    if(p<2) continue;
                    int target=0;
                    if(l==3) for(int axis=0;axis<3;++axis)
                        if(int(q.N(axis))-(axis==k ? 2 : 0)==1) target=axis;
                    trace(target,j)=p*(p-1)*norm;
                }
            }
            Eigen::FullPivLU<MatrixXd> lu(trace);
            if(lu.dimensionOfKernel()!=count) throw std::runtime_error("Invalid angular trace rank.");
            t.block(row,col,n,count)=lu.kernel();
        }
        row+=n;
        col+=count;
    }
    t.conservativeResize(row,col);
    Eigen::LLT<MatrixXd> chol(t.transpose()*overlap*t);
    if(chol.info()!=Eigen::Success) throw std::runtime_error("Singular pure AO metric.");
    const MatrixXd x=chol.matrixL().solve(t.transpose()).transpose();
    if(!((x.transpose()*overlap*x-MatrixXd::Identity(col,col)).norm()<1.e-9))
        throw std::runtime_error("Loss of orthogonality in pure AO space.");
    return x;
}

// RestrictedHartreeFock::CalculateMp2Energy uses square MO coefficients.
// Here C is rectangular. Transform only occupied-virtual pairs, exactly
// as in its selective path, with no discarded trace directions in the sum.
inline double correlation(const RestrictedHartreeFock& hf,const MatrixXd& c,const VectorXd& eps) {
    const int n=int(c.rows()), o=int(hf.nrOccupiedLevels), v=int(c.cols())-o;
    if(v<=0 || !(eps[o]-eps[o-1]>1.e-8)) throw std::runtime_error("Invalid pure RHF gap.");
    const auto eri=hf.integralsRepository.GetSpatialIntegrals();
    MatrixXd half(o*v,n*(n+1)/2), pairs(o*v,o*v), input(n,n), work(n,o);
    const auto transform=[&](double* dst) {
        Eigen::Map<MatrixXd> block(dst,v,o);
        work.noalias()=input*c.leftCols(o);
        block.noalias()=c.rightCols(v).transpose()*work;
    };
    int mn=0;
    for(int m=0;m<n;++m) for(int r=0;r<=m;++r) {
        for(int k=0;k<n;++k) for(int l=0;l<=k;++l)
            input(k,l)=input(l,k)=eri(m,r,k,l);
        transform(half.col(mn++).data());
    }
    for(int jb=0;jb<o*v;++jb) {
        mn=0;
        for(int m=0;m<n;++m) for(int r=0;r<=m;++r)
            input(m,r)=input(r,m)=half(jb,mn++);
        transform(pairs.col(jb).data());
    }
    pairs=((pairs+pairs.transpose())*.5).eval();
    double energy=0.;
    for(int i=0;i<o;++i) for(int j=0;j<o;++j)
        for(int a=0;a<v;++a) for(int b=0;b<v;++b) {
            const double g=pairs(i*v+a,j*v+b), exchange=pairs(i*v+b,j*v+a);
            energy+=g*(2*g-exchange)/(eps[i]+eps[j]-eps[o+a]-eps[o+b]);
        }
    if(!std::isfinite(energy)) throw std::runtime_error("Nonfinite pure MP2 correlation.");
    return energy;
}

struct Reference : RestrictedHartreeFock {
    using HartreeFockAlgorithm::InitialSCFFock;
    using HartreeFockAlgorithm::BuildSCFFock;
};
} // namespace spherical_detail

// Arguments are mass-weighted displacements as in CO2::position(). The
// project builds the usual Cartesian AO operators, ERIs and physical RHF
// Fock matrix. Diagonalization and DIIS use only the pure subspace.
inline SphericalEnergy sphericalMP2(const CO2& model,double bend=0.,double sym=0.,double asym=0.) {
    auto molecule=MoleculeAt(model.s,model.position(bend,sym,asym));
    spherical_detail::Reference hf;
    hf.integralsRepository.SetUseLotsOfMemory(true);
    hf.Init(&molecule);
    const MatrixXd x=spherical_detail::projection(molecule,hf.GetOverlapMatrix().matrix);
    const int o=int(hf.nrOccupiedLevels);
    if(o<=0 || o>=x.cols()) throw std::invalid_argument("Invalid spherical occupation.");
    for(double guess:{.75,0.}) {
        hf.initGuess=guess;
        MatrixXd f=x.transpose()*hf.InitialSCFFock()*x;
        DIIS<MatrixXd,10,3> history;
        double previous=std::numeric_limits<double>::infinity();
        for(int iter=0;iter<120;++iter) {
            Eigen::SelfAdjointEigenSolver<MatrixXd> es(f);
            if(es.info()!=Eigen::Success) throw std::runtime_error("Pure RHF diagonalization failed.");
            const auto occupied=es.eigenvectors().leftCols(o);
            const MatrixXd p=occupied*occupied.transpose(), c=x*occupied;
            MatrixXd d=2.*c*c.transpose(), ao;
            d=((d+d.transpose())*.5).eval();
            hf.BuildSCFFock(iter,d,ao);
            const double energy=molecule.NuclearRepulsionEnergy()+.5*d.cwiseProduct(hf.h+ao).sum();
            MatrixXd next=x.transpose()*ao*x;
            next=((next+next.transpose())*.5).eval();
            const MatrixXd error=p*next-next*p;
            if(std::abs(energy-previous)<1.e-11 && error.norm()<1.e-9) {
                // Use canonical orbitals of the physical Fock matrix and
                // require the same occupied projector after diagonalization.
                es.compute(next);
                if(es.info()!=Eigen::Success) throw std::runtime_error("Pure RHF canonicalization failed.");
                const auto finalOcc=es.eigenvectors().leftCols(o);
                if((finalOcc*finalOcc.transpose()-p).norm()<1.e-8) {
                    const double mp=spherical_detail::correlation(hf,x*es.eigenvectors(),es.eigenvalues());
                    return {int(x.rows()),int(x.cols()),energy,mp};
                }
            }
            previous=energy;
            if(history.AddValueAndError(next,error)) history.Estimate(next,true);
            else next=.5*(next+f);
            f.swap(next);
        }
    }
    throw std::runtime_error("Spherical CO2 RHF failed to converge.");
}
} // namespace co2
