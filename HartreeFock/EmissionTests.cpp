#include "CISGeometry.h"
#include "EnergySurface.h"
#include "CITracking.h"
#include "RestrictedHartreeFock.h"
#include <Eigen/LU>
#include <iostream>
#include <filesystem>

namespace {
    // Independent small-system reference. Explicitly replace occupied
    // columns, including both same-spin and opposite-spin products.
    double determinantOverlap(const HartreeFock::CISGeometry& a,const HartreeFock::CISGeometry& b) {
        const auto cross=HartreeFock::CICrossOverlap(a.molecule,b.molecule);
        const Eigen::Index n=a.amplitudes.rows();
        const Eigen::MatrixXd o=a.orbitals.leftCols(n),p=b.orbitals.leftCols(n);
        const auto det=[&](const auto& x,const auto& y) {
            return (x.transpose()*cross*y).determinant();
        };
        double result=0.;
        for (int i=0;i<n;++i) for (int u=0;u<a.amplitudes.cols();++u) {
            auto x=o;
            x.col(i)=a.orbitals.col(n+u);
            for (int j=0;j<n;++j) for (int v=0;v<b.amplitudes.cols();++v) {
                auto y=p;
                y.col(j)=b.orbitals.col(n+v);
                result+=a.amplitudes(i,u)*b.amplitudes(j,v)*
                    (det(o,p)*det(x,y)+det(o,y)*det(x,p));
            }
        }
        return result;
    }
}

void runEmissionTests(const std::filesystem::path& sto) {
    using namespace HartreeFock;
    Chemistry::Basis basis;
    basis.Load(sto.string());
    for (bool water : {false,true}) {
        SurfaceSpec spec;
        auto& m=spec.molecule;
        m.atoms={*basis.FindAtomByZ(water ? 8 : 3),*basis.FindAtomByZ(1)};
        if (water) m.atoms.push_back(*basis.FindAtomByZ(1));
        m.alphaElectrons=m.betaElectrons=water ? 5 : 2;
        m.atoms[1].SetPosition(water ? Vector3D<double>(.1,1.3,-1.2) : Vector3D<double>(0.,0.,3.));
        if (water) m.atoms[2].SetPosition({.4,-1.5,-1.1});
        m.Init();
        spec.method=PostHFMethod::CIS;
        spec.root=1;
        RestrictedHartreeFock hf;
        hf.normalIterAfterDIIS=0;
        hf.Init(&m);
        hf.Calculate();
        auto state=EvaluateCISGeometry(hf,1);
        if (water) {
            auto mixed=EvaluateCISGeometry(hf,2);
            mixed.amplitudes=(mixed.amplitudes+state.amplitudes)/std::sqrt(2.);
            mixed.gapHartree=.5*(mixed.gapHartree+state.gapHartree);
            bool rejected=false;
            try { AnalyticalCIS(hf,mixed); }
            catch(const std::invalid_argument&) { rejected=true; }
            if (!rejected) throw std::runtime_error("CIS gradient accepted a superposition of distinct roots");
        }
        auto prev=state;
        prev.orbitals.col(0)*=-1;
        prev.amplitudes.row(0)*=-1;
        if(prev.amplitudes.cols()>1) {
            const int no=int(prev.amplitudes.rows());
            prev.orbitals.col(no).swap(prev.orbitals.col(no+1));
            prev.amplitudes.col(0).swap(prev.amplitudes.col(1));
        }
        // Request a different index. The anchor must recover the first root.
        const auto follow=EvaluateCISGeometry(hf,2,&prev);
        if(follow.root!=1 || follow.overlap<.999999 ||
           (follow.transitionDipole-state.transitionDipole).norm()>1.e-7)
            throw std::runtime_error("CIS orbital phase, ordering or state tracking");
        prev.amplitudes*=-1.;
        if ((EvaluateCISGeometry(hf,1,&prev).transitionDipole+state.transitionDipole).norm()>1.e-7)
            throw std::runtime_error("CIS phase continuity");
        auto shifted=m;
        shifted.atoms[1].SetPosition(m.atoms[1].position+Vector3D<double>(.06,-.03,.08));
        RestrictedHartreeFock displaced;
        displaced.normalIterAfterDIIS=0;
        displaced.Init(&shifted);
        displaced.Calculate();
        const auto tracked=EvaluateCISGeometry(displaced,1,&prev);
        if (!(std::abs(tracked.overlap-determinantOverlap(prev,tracked))<1.e-11))
            throw std::runtime_error("CIS tracked overlap vs direct determinants");
        auto stale=state;
        stale.molecule=shifted;
        bool rejected=false;
        try { AnalyticalCIS(hf,stale); } catch (const std::invalid_argument&) { rejected=true; }
        if (!rejected) throw std::runtime_error("CIS gradient accepted a different geometry");
        stale.molecule.atoms[0].Z=1;
        rejected=false;
        try { EvaluateCISGeometry(hf,1,&stale); } catch (const std::invalid_argument&) { rejected=true; }
        if (!rejected) throw std::runtime_error("CIS overlap accepted a different molecule");
        DerivativeRequest req;
        req.gradient=DerivativeMethod::Compare;
        req.extrapolate=true;
        const auto result=Differentiate(spec,CoordinatesBohr(m),req);
        // PySCF 2.15.1 RHF/TDA first singlet from tests/derivative_reference.py.
        Eigen::VectorXd expected(water ? 9 : 6);
        if (water)
            expected << .089051032360,-.214927867129,-.310614214456,-.003413001743,-.126829989453,
                .086494166758,-.085638030617,.341757856582,.224120047698;
        else expected << 0.,0.,.009475521498,0.,0.,-.009475521498;
        const double energy=water ? -74.50088171022118 : -7.69643650618191;
        const double error=(result.gradient-expected).cwiseAbs().maxCoeff();
        std::cout << "PySCF CIS gradient maximum error " << error << '\n';
        if (!(error<1.e-6 && std::abs(result.center.totalHartree-energy)<1.e-8))
            throw std::runtime_error("First singlet CIS energy or gradient vs PySCF");
        std::cout << "CIS total gradient discrepancy " << result.gradientComparison->maximum << '\n';
        if (!(result.gradientComparison->maximum<1.e-6 &&
            std::abs(result.center.totalHartree-hf.GetTotalEnergy()-state.gapHartree)<1.e-8))
            throw std::runtime_error("CIS total gradient or energy mismatch");
    }
}
