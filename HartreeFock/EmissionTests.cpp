#include "CISGeometry.h"
#include "CISInitialGuess.h"
#include "EOMCISGuess.h"
#include "CCSpace.h"
#include "EnergySurface.h"
#include "CITracking.h"
#include "NOCI.h"
#include "RestrictedHartreeFock.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "UnrestrictedHartreeFock.h"
#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <iostream>
#include <filesystem>
#include <limits>

namespace {
    using Spectral::CISAlgorithm;

    // Independent full spin-orbital CIS construction and singlet projection.
    // Check guesses directly, since EOM can converge even with wrong seeds.
    void checkEOMSeeds(HartreeFock::EOM::Space s) {
        Eigen::MatrixXd full=s.gaps.head(s.singles).asDiagonal();
        for(int i=0;i<s.singles;++i) for(int j=0;j<s.singles;++j) {
            const auto& x=s.states[i];
            const auto& y=s.states[j];
            full(i,j)+=s.g(s.o+x.a,y.i,x.i,s.o+y.a);
        }
        if(s.restricted) {
            Eigen::MatrixXd q=Eigen::MatrixXd::Zero(s.singles,s.singles/2);
            int col=0;
            for(int i=0;i<s.o;i+=2) for(int a=0;a<s.v;a+=2,++col)
                for(int p=0;p<2;++p) q(s.single(i+p,a+p)-1,col)=std::sqrt(.5);
            full=(q.transpose()*full*q).eval();
        }
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> ref(full);
        for(auto alg : {CISAlgorithm::Automatic,CISAlgorithm::Dense,CISAlgorithm::Davidson}) {
            const auto g=HartreeFock::EOM::cisGuesses(s,3,alg);
            if((g.products>0)!=(alg==CISAlgorithm::Davidson) ||
               !g.energies.isApprox(ref.eigenvalues().head(3),1.e-8) ||
               !(g.vectors.transpose()*g.vectors).isIdentity(1.e-9) ||
               (full*g.vectors-g.vectors*g.energies.asDiagonal()).norm()>2.e-9)
                throw std::runtime_error("Incorrect projected CIS guesses for EOM");
        }
        s.gaps[0]=std::numeric_limits<double>::quiet_NaN();
        try { HartreeFock::EOM::cisGuesses(s,3,CISAlgorithm::Automatic); }
        catch(const std::runtime_error&) { return; }
        throw std::runtime_error("Automatic EOM accepted non-finite CIS seed data");
    }

    void checkAtomicSeeds(const Chemistry::Basis& basis) {
        using namespace HartreeFock;
        // A request for only one component of an atomic P multiplet must
        // still orient the whole triplet, even after a virtual rotation.
        Systems::Molecule atom;
        atom.atoms={*basis.FindAtomByZ(4)};
        atom.alphaElectrons=atom.betaElectrons=2;
        atom.Init();
        RestrictedHartreeFock be;
        be.normalIterAfterDIIS=0;
        be.alpha=.3;
        be.initGuess=0.;
        be.enforceAtomicSymmetry=true;
        be.Init(&atom);
        be.Calculate();
        be.C.applyOnTheRight(2,3,Eigen::JacobiRotation<double>(.8,.6));
        DeltaSCFOptions opt;
        opt.cisGuided=true;
        opt.cisAlgorithm=CISAlgorithm::Davidson;
        const auto started=CalculateDeltaSCF(be,opt);
        const auto& mu=started.spectrum.transitions.at(0).transitionDipole;
        if(started.spectrum.cisAlgorithm!=CISAlgorithm::Davidson ||
           !(std::abs(mu.X)>1.e-4 && std::abs(mu.Y)+std::abs(mu.Z)<1.e-8))
            throw std::runtime_error("Davidson atomic Delta-SCF lost the first P component");
        NOCIOptions noci{{2,1}};
        noci.cisAlgorithm=CISAlgorithm::Davidson;
        const auto mixed=CalculateNOCI(be,noci);
        noci.cisAlgorithm=CISAlgorithm::Dense;
        const auto dense=CalculateNOCI(be,noci);
        if(mixed.spectrum.cisAlgorithm!=CISAlgorithm::Davidson ||
           dense.spectrum.cisAlgorithm!=CISAlgorithm::Dense ||
           mixed.configurations[1].cisRoot!=2 || mixed.configurations[2].cisRoot!=1 ||
           !mixed.energiesHartree.isApprox(dense.energiesHartree,1.e-9))
            throw std::runtime_error("Davidson NOCI seed selection");
        bool rejected=false;
        try { EvaluateCISGeometry(be,1,nullptr,CISAlgorithm::Davidson); }
        catch(const std::runtime_error& ex) {
            rejected=std::string(ex.what()).find("degenerate CIS root")!=std::string::npos;
        }
        if(!rejected) throw std::runtime_error("Partial CIS derivative accepted an unresolved P cluster");
        be.enforceAtomicSymmetry=false;
        if(MakeCISInitialGuess(be,1,{},CISAlgorithm::Davidson).cisAlgorithm!=CISAlgorithm::Dense)
            throw std::runtime_error("Unoriented degenerate CIS seed needs a dense fallback");

        Systems::Molecule ion;
        ion.atoms={*basis.FindAtomByZ(3)};
        ion.alphaElectrons=2;
        ion.betaElectrons=1;
        ion.Init();
        UnrestrictedHartreeFock li;
        li.normalIterAfterDIIS=0;
        li.alpha=.3;
        li.initGuess=0.;
        li.enforceAtomicSymmetry=true;
        li.addAsymmetry=false;
        li.Init(&ion);
        li.Calculate();
        const auto u=MakeCISInitialGuess(li,1,{},CISAlgorithm::Davidson);
        const auto d=MakeCISInitialGuess(li,1,{},CISAlgorithm::Dense);
        if(u.cisAlgorithm!=CISAlgorithm::Davidson || u.spin!=d.spin ||
           std::abs(u.energyHartree-d.energyHartree)>1.e-9 ||
           std::abs(u.weight-d.weight)>1.e-8 ||
           std::abs(u.particle.dot(d.particle))<.999999 || std::abs(u.hole.dot(d.hole))<.999999)
            throw std::runtime_error("UCIS Davidson seed changed spin or NTO");
        checkEOMSeeds(EOM::Space(li));

        // An extra p shell gives neon a single, isolated 2p -> 3p
        // singlet S state with *three* equal NTO weights. Its CIS energy is
        // unambiguous but its individual leading pair depends on the SVD.
        Systems::Molecule neon;
        neon.atoms={*basis.FindAtomByZ(10)};
        neon.atoms.front().AddShell("P");
        auto& shell=neon.atoms.front().shells.back();
        shell.AddGaussians(.15);
        shell.Normalize();
        neon.alphaElectrons=neon.betaElectrons=5;
        neon.Init();
        RestrictedHartreeFock ne;
        ne.normalIterAfterDIIS=0;
        ne.enforceAtomicSymmetry=true;
        ne.alpha=.3;
        ne.initGuess=0.;
        ne.Init(&neon);
        ne.Calculate();
        RestrictedConfigurationIInteractionSingles singles(&ne);
        if(!ne.converged || !singles.Init()) throw std::runtime_error("Neon seed reference failed");
        const auto lines=singles.getSingletCISSpectrum().transitions;
        for(int i=0;i+1<int(lines.size());++i) {
            if((i && lines[i].energy-lines[i-1].energy<1.e-6) ||
               lines[i+1].energy-lines[i].energy<1.e-6) continue;
            const auto densePair=MakeCISInitialGuess(ne,i+1,{},CISAlgorithm::Dense);
            if(std::abs(densePair.weight-1./3.)>1.e-8) continue;
            const auto selected=MakeCISInitialGuess(ne,i+1,{},CISAlgorithm::Davidson);
            if(selected.cisAlgorithm!=CISAlgorithm::Dense ||
               std::abs(selected.particle.dot(densePair.particle))<.999999 ||
               std::abs(selected.hole.dot(densePair.hole))<.999999)
                throw std::runtime_error("Degenerate NTOs changed the selected determinant");
            return;
        }
        throw std::runtime_error("Missing isolated neon singlet with degenerate NTOs");
    }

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
    checkAtomicSeeds(basis);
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
            checkEOMSeeds(EOM::Space(hf));
            const auto high=EvaluateCISGeometry(hf,4,nullptr,CISAlgorithm::Dense);
            const auto expanded=EvaluateCISGeometry(hf,1,&high,CISAlgorithm::Davidson);
            if(expanded.root!=4 || expanded.overlap<.999999 ||
               expanded.cisAlgorithm!=CISAlgorithm::Davidson ||
               (expanded.transitionDipole-high.transitionDipole).norm()>1.e-8)
                throw std::runtime_error("CIS tracking missed a root outside the initial prefix");
            auto ambiguous=state;
            ambiguous.amplitudes=(state.amplitudes+high.amplitudes)/std::sqrt(2.);
            bool ambiguity=false;
            try { EvaluateCISGeometry(hf,1,&ambiguous,CISAlgorithm::Davidson); }
            catch(const std::runtime_error& ex) {
                ambiguity=std::string(ex.what()).find("Ambiguous CIS root")!=std::string::npos;
            }
            if(!ambiguity) throw std::runtime_error("CIS tracking missed an omitted competitor");
            spec.cisAlgorithm=CISAlgorithm::Davidson;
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
        if(result.center.cisAlgorithm!=(water ? CISAlgorithm::Davidson : CISAlgorithm::Dense))
            throw std::runtime_error("CIS surface solver selection");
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
