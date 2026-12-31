#include "InfraredMeasurement.h"
#include "HartreeFockEigenABI.h"
#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace HartreeFock {
std::vector<InfraredPole> InfraredPoles(const std::vector<InfraredLine>& input,
                                    const InfraredMeasurement& p,const std::atomic_bool* cancel) {
    using C=std::complex<double>;
    if(!(p.pressureAtm>=0. && p.lorentzHwhmCmPerAtm>=0. && std::isfinite(p.pressureAtm) &&
         std::isfinite(p.lorentzHwhmCmPerAtm))) throw std::invalid_argument("Check pressure and collision width.");
    std::vector<InfraredPole> poles(input.size());
    std::vector<std::pair<std::size_t,int>> blocks;
    std::size_t start=0,largest=0;
    for(std::size_t i=0;i<input.size();++i) {
        if(cancel && *cancel) throw std::runtime_error("IR measurement cancelled.");
        const auto& l=input[i];
        const double g=l.selfHwhmCmPerAtm==-1. ? p.lorentzHwhmCmPerAtm : l.selfHwhmCmPerAtm;
        if(!(l.wavenumberCm>0. && l.massU>0. && l.strengthKmPerMol>=0. && g>=0.) ||
            !std::isfinite(l.wavenumberCm) || !std::isfinite(l.massU) ||
            !std::isfinite(l.strengthKmPerMol) || !std::isfinite(g) || !std::isfinite(l.transferFromPrevious) ||
            !std::isfinite(p.pressureAtm*g) || !std::isfinite(p.pressureAtm*l.transferFromPrevious))
            throw std::invalid_argument("Check IR line position, integrated strength, mass and collision coefficients.");
        if(l.transferFromPrevious && (!i || l.massU!=input[i-1].massU))
            throw std::invalid_argument("A relaxation block must belong to a single isotopologue.");
        poles[i]={l.wavenumberCm,l.massU,p.pressureAtm*g,l.strengthKmPerMol,0.};
        if(!l.transferFromPrevious) start=i;
        if(i>start && (i+1==input.size() || !input[i+1].transferFromPrevious) && p.pressureAtm) {
            largest=(std::max)(largest,i-start+1);
            if(largest>1024) throw std::length_error("IR relaxation block exceeds 1024 lines.");
            blocks.emplace_back(start,int(i-start+1));
        }
    }
    if(blocks.empty()) return poles;
    // The operator H = diag(nu) - i P W is complex symmetric. Its
    // resolvent uses transpose, not Hermitian, products. Center each
    // block to avoid loss of precision in narrow Q branches.
    RunSurfaceJobs(p.jobs,blocks.size(),192.*largest*largest,"Mixing rotational lines",p.progress,cancel,
        [&](std::size_t block,const std::atomic_bool* stop) {
        const auto [first,n]=blocks[block];
        const double ref=poles[first].centerCm;
        Eigen::MatrixXcd h=Eigen::MatrixXcd::Zero(n,n);
        Eigen::VectorXd dipole(n);
        double pivot=0.;
        for(int i=0;i<n;++i) {
            const auto& l=poles[first+i];
            h(i,i)=C(l.centerCm-ref,-l.hwhmCm);
            dipole[i]=std::sqrt(l.absorption);
            const double r=input[first+i].transferFromPrevious*p.pressureAtm;
            if(i) h(i-1,i)=h(i,i-1)=C(0.,r);
            pivot=l.hwhmCm-(i ? r*r/pivot : 0.);
            if(!(pivot>0.)) throw std::invalid_argument("Nonpositive IR relaxation matrix.");
        }
        Eigen::ComplexEigenSolver<Eigen::MatrixXcd> solve(h);
        if(solve.info()!=Eigen::Success) throw std::runtime_error("IR relaxation eigenproblem did not converge.");
        // For H = V diag(z) V^-1 the residues are (d^T V)_k (V^-1 d)_k.
        // Near coincident poles the computed columns need not be mutually
        // transpose-orthogonal. Solve for V^-1 d rather than approximating
        // its kth entry by (v_k^T d)/(v_k^T v_k).
        const auto& vectors=solve.eigenvectors();
        Eigen::FullPivLU<Eigen::MatrixXcd> basis(vectors);
        if(!basis.isInvertible() || !(basis.rcond()>1.e-10))
            throw std::runtime_error("Ill-conditioned IR relaxation pole.");
        const Eigen::VectorXcd coefficients=basis.solve(dipole.cast<C>());
        C area=0.;
        for(int k=0;k<n;++k) {
            if(stop && *stop) throw std::runtime_error("Line mixing cancelled.");
            const auto z=solve.eigenvalues()[k];
            if(!(z.imag()<0. && ref+z.real()>0.))
                throw std::runtime_error("Ill-conditioned IR relaxation pole.");
            const C residue=(vectors.col(k).transpose()*dipole).value()*coefficients[k];
            area+=residue;
            poles[first+k]={ref+z.real(),input[first].massU,-z.imag(),residue.real(),residue.imag()};
        }
        if(!(std::abs(area-dipole.squaredNorm())<=1.e-8*dipole.squaredNorm()))
            throw std::runtime_error("Line mixing failed the integrated intensity sum rule.");
    });
    return poles;
}
}
