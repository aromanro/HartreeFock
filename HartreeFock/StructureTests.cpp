#include "EnergySurface.h"
#include "GaussianDerivatives.h"
#include "Constants.h"
#include "Relaxation.h"
#include "Tests.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include "SpinOrbitalCCSD.h"
#include <Eigen/Geometry>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <new>
#include <random>
#include <sstream>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    using Eigen::VectorXd;
    using Eigen::Vector3d;
    using Method = DerivativeMethod;

    void require(bool value, const char* message)
    {
        if (!value) throw std::runtime_error(message);
    }

    void checkSensitivity(const std::optional<StepSensitivity>& reported,
        const Eigen::MatrixXd& coarse, const Eigen::MatrixXd& fine)
    {
        const Eigen::ArrayXXd delta=(fine-coarse).array();
        require(reported && std::abs(reported->maximum-delta.abs().maxCoeff())<1.e-12 &&
            std::abs(reported->rms-std::sqrt(delta.square().mean()))<1.e-12,
            "Incorrect change between full and half step derivatives.");
    }

    template<class Action>
    void reject(Action action)
    {
        try { action(); }
        catch (const std::invalid_argument&) { return; }
        catch (const std::runtime_error&) { return; }
        throw std::runtime_error("Invalid surface calculation was accepted.");
    }

    SurfaceSpec geometry(const Chemistry::Basis& basis, const std::string& xyz)
    {
        std::istringstream input(xyz);
        SurfaceSpec s;
        s.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr);
        return s;
    }

    void inputChecks(const Chemistry::Basis& basis, SurfaceSpec s)
    {
        const auto x=CoordinatesBohr(s.molecule);
        std::istringstream input("2\nAngstrom\nH 0 0 0\nH 0 0 0.7408480947616\n");
        auto angstrom=ReadXYZ(input,basis,GeometryUnit::Angstrom);
        require((CoordinatesBohr(angstrom)-x).norm()<1.e-12,"Incorrect XYZ conversion.");
        reject([&]{geometry(basis,"2\nshort\nH 0 0 0\n");});
        reject([&]{geometry(basis,"1\nmissing\nUnknown 0 0 0\n");});
        reject([&]{geometry(basis,"2\nclash\nH 0 0 0\nH 0 0 0\n");});
        const auto center=EvaluateSurface(s,x);
        std::atomic_bool cancel{true};
        reject([&]{Differentiate(s,center,{},&cancel);});
        reject([&]{EvaluateSurface(s,x.head(3));});
        auto changed=center;
        changed.coordinates[0]=1.;
        reject([&]{EvaluateSurface(s,x,&changed);});
        auto invalid=s;
        auto& primitives=invalid.molecule.atoms[0].shells[0].basisFunctions[0].gaussianOrbitals;
        primitives[0].alpha=-1.;
        reject([&]{MoleculeAt(invalid,x);});
        primitives.clear();
        reject([&]{MoleculeAt(invalid,x);});
        s.molecule.ElectricField.X=.01;
        reject([&]{EvaluateSurface(s,x);});
        s.molecule.ElectricField.X=0.;
        s.maxIterations=1;
        reject([&]{EvaluateSurface(s,x);});
        s.maxIterations=3000;
        DerivativeRequest bad;
        bad.gradient=Method::Numerical;
        bad.step=1.e-15;
        reject([&]{Differentiate(s,center,bad);});
        bad.step=1.4;
        try {
            Differentiate(s,center,bad);
            throw std::logic_error("Accepted a stencil with colliding nuclei.");
        } catch (const std::runtime_error& e) {
            require(std::string(e.what()).find("atom 1 z")!=std::string::npos,"Missing displacement diagnostic.");
        }
        require(EvaluateSurface(s,x,&center).coordinates==x,"Failed displacement modified its anchor.");
    }

    void checkTripletOxygen(const Chemistry::Basis& basis, int index, double step, double expected,
        bool reverseScan=false)
    {
        // Construct the exact scan coordinates. Rounding them to a decimal
        // literal can change which nearly degenerate orbitals DIIS selects.
        auto m=geometry(basis,"2\nO2\nO 0 0 0\nO 1 0 0\n").molecule;
        const double x=(.6+index*step)/(2.*Bohr);
        m.atoms[0].SetPosition({-x,0,0});
        m.atoms[1].SetPosition({ x,0,0});
        m.alphaElectrons=9;
        m.betaElectrons=7;
        m.Init();
        struct CheckedUHF : UnrestrictedHartreeFock {
            void checkOrbitals() const
            {
                Eigen::MatrixXd f,g;
                BuildSCFFock(maxDIISiterations,SCFDensityPlus(),f,&SCFDensityMinus(),&g);
                auto check=[&](const Eigen::MatrixXd& c,int n,const Eigen::MatrixXd& density,
                               const Eigen::MatrixXd& fock,const VectorXd& eps) {
                    const auto occ=c.leftCols(n);
                    require((density-occ*occ.transpose()).norm()<1.e-8 &&
                        (c.transpose()*GetOverlapMatrix().matrix*c).isIdentity(1.e-8) &&
                        (c.transpose()*fock*c-eps.asDiagonal().toDenseMatrix()).norm()<1.e-8,
                        "Recovered UHF orbitals do not match the density and physical Fock matrix.");
                };
                check(Cplus,9,DensityMatrixPlus,f,eigenvalsplus);
                check(Cminus,7,DensityMatrixMinus,g,eigenvalsminus);
                require(HOMOEnergy==(std::max)(eigenvalsplus[8],eigenvalsminus[6]),
                    "Recovered UHF solution retained the wrong HOMO energy.");
            }
        } hf;
        hf.addAsymmetry=false;
        hf.initGuess=1.75;
        hf.alpha=.3;
        hf.normalIterAfterDIIS=0;
        hf.reuseDensity=false;
        hf.Init(&m);
        const double energy=hf.CalculateStable();
        require(hf.converged && energy==hf.GetTotalEnergy() && std::abs(energy-expected)<1.e-8,
            "Stretched triplet O2 failed to reach the lower stable solution.");
        hf.checkOrbitals();

        // On compression the minimum at 2.9 angstrom remains stable but
        // becomes the higher solution between 2.8 and 2.7 angstrom.
        if (reverseScan) {
            hf.reuseDensity=true;
            const double reverse[]={-149.517482264467,-149.517338749621,-149.517264993664};
            for (int k=0;k<3;++k) {
                const double r=(3.2-.1*(4+k))/(2.*Bohr);
                m.atoms[0].SetPosition({-r,0,0});
                m.atoms[1].SetPosition({ r,0,0});
                m.Init();
                hf.Init(&m);
                const double e=hf.CalculateStable();
                require(hf.converged && std::abs(e-reverse[k])<1.e-8,
                    "Reverse O2 scan continued along the higher local minimum.");
                hf.checkOrbitals();
            }
        }
    }

    void checkStabilityRestarts(const Chemistry::Basis& sto, const std::filesystem::path& directory)
    {
        auto oxygen=geometry(sto,"2\nO2\nO 0 0 0\nO 1 0 0\n").molecule;
        oxygen.atoms[0].SetPosition({-.8/Bohr,0,0});
        oxygen.atoms[1].SetPosition({ .8/Bohr,0,0});
        oxygen.Init();
        // Both solves fit individually. Sharing one budget leaves the
        // rotated solution without time for its final physical check.
        RestrictedHartreeFock limited(155);
        limited.initGuess=1.75;
        limited.alpha=.3;
        limited.normalIterAfterDIIS=0;
        limited.Init(&oxygen);
        const double lower=limited.CalculateStable();
        require(limited.converged && std::abs(lower+147.3944179367)<1.e-8,
            "O2 stability restart did not get a fresh SCF budget.");

        // Force a failed density reuse without relying on a particular
        // eigensolver's roundoff. The cold retry must discard the history
        // and pass the same physical check as the original calculation.
        struct FailedWarmStart : RestrictedHartreeFock {
            FailedWarmStart() : RestrictedHartreeFock(80) {}
            int warmStarts=0, coldStarts=0;
            double Step(int i) override
            {
                if (i==0) {
                    if (startFromDensity) ++warmStarts;
                    else ++coldStarts;
                }
                const double change=RestrictedHartreeFock::Step(i);
                return startFromDensity ? 1. : change;
            }
        } scan;
        scan.normalIterAfterDIIS=0;
        scan.reuseDensity=true;
        auto hydrogen=geometry(sto,"2\nH2\nH 0 0 0\nH 0 0 1.4\n").molecule;
        scan.Init(&hydrogen);
        const double first=scan.CalculateStable();
        scan.Init(&hydrogen);
        const double retried=scan.CalculateStable();
        require(scan.converged && scan.coldStarts==2 && scan.warmStarts==1 && std::abs(retried-first)<1.e-10,
            "A failed warm start did not retry the configured SCF guess exactly once.");

        // Force a failed first solve and interrupt the second spin guess.
        // A successful first guess must never mask cancellation.
        struct InterruptedRetry : UnrestrictedHartreeFock {
            InterruptedRetry() : UnrestrictedHartreeFock(100) {}
            int guesses=0;
            double Step(int i) override
            {
                const double change=UnrestrictedHartreeFock::Step(i);
                if (!startFromDensity) return 1.;
                if (i==0 && ++guesses==2) terminate=true;
                return change;
            }
        } interrupted;
        interrupted.addAsymmetry=false;
        interrupted.normalIterAfterDIIS=0;
        interrupted.useOrthonormalBasis=true;
        interrupted.Init(&hydrogen);
        const double cancelled=interrupted.CalculateStable();
        require(interrupted.guesses==2 && interrupted.terminate && !interrupted.converged &&
            interrupted.UseDIIS && cancelled==interrupted.GetTotalEnergy(),
            "Cancellation during UHF recovery returned a completed calculation.");

        Chemistry::Basis split;
        split.Load((directory/"6-31g.1.nw").string());
        // Compare independent cold solves with the minima from short-to-long
        // scans. A small budget exposes the stalled occupations quickly.
        auto stretchedRHF=[&](const std::string& xyz,double distance,double expected) {
            auto dimer=geometry(split,xyz).molecule;
            const double x=distance/(2.*Bohr);
            dimer.atoms[0].SetPosition({-x,0,0});
            dimer.atoms[1].SetPosition({ x,0,0});
            dimer.Init();
            for (bool orthogonal : {false,true}) {
                RestrictedHartreeFock hf(400);
                hf.useOrthonormalBasis=orthogonal;
                hf.initGuess=1.75;
                hf.alpha=.3;
                hf.normalIterAfterDIIS=0;
                hf.Init(&dimer);
                const double e=hf.CalculateStable();
                require(hf.converged && std::abs(e-expected)<1.e-8,
                    "Stretched RHF cold start failed to recover the scan minimum.");
            }
        };
        stretchedRHF("2\nF2\nF 0 0 0\nF 1 0 0\n",4.6,-198.325130480581);
        stretchedRHF("2\nN2\nN 0 0 0\nN 1 0 0\n",6.25,-108.192032578964);
        stretchedRHF("2\nCO\nC 0 0 0\nO 1 0 0\n",6.25,-112.244137064555);
        stretchedRHF("2\nHF\nH 0 0 0\nF 1 0 0\n",4.5,-99.567998788578);

        // A slow physical mode remains after the initial DIIS window.
        auto water=geometry(split,"3\nH2O\nO 0 0 0\nH 1 0 0\nH 0 1 0\n").molecule;
        const double halfAngle=106.*std::acos(-1.)/360.;
        const double waterX=.9572*2.2*std::sin(halfAngle)/Bohr;
        const double waterZ=.9572*2.2*std::cos(halfAngle)/Bohr;
        water.atoms[1].SetPosition({waterX,0,waterZ});
        water.atoms[2].SetPosition({-waterX,0,waterZ});
        water.Init();
        RestrictedHartreeFock slow;
        slow.initGuess=1.75;
        slow.alpha=.3;
        slow.normalIterAfterDIIS=0;
        slow.Init(&water);
        const double refined=slow.CalculateStable();
        require(slow.converged && std::abs(refined+75.522125229308)<1.e-8,
            "Stretched water stalled after the initial DIIS window.");

        checkTripletOxygen(sto,29,.05,-147.563472932111);
        checkTripletOxygen(split,15,.1,-149.514911209318);
        checkTripletOxygen(split,20,.1,-149.517264993664);
        checkTripletOxygen(split,22,.1,-149.517482264467);
        checkTripletOxygen(split,23,.1,-149.517666510225,true);
        auto m=geometry(split,"2\nO2\nO -2 0 0\nO 2 0 0\n").molecule;
        RestrictedHartreeFock rhf;
        rhf.initGuess=1.75;
        rhf.alpha=.3;
        rhf.normalIterAfterDIIS=0;
        rhf.Init(&m);
        const double energy=rhf.CalculateStable();
        require(rhf.converged && std::abs(energy+149.3211078223)<1.e-8,
            "Split-valence O2 failed to relax after the first SCF state.");

        auto boron=geometry(sto,"2\nB2\nB 0 0 0\nB 1 0 0\n").molecule;
        boron.alphaElectrons=6;
        boron.betaElectrons=4;
        UnrestrictedHartreeFock uhf;
        uhf.initGuess=1.75;
        uhf.addAsymmetry=false;
        uhf.alpha=.3;
        uhf.normalIterAfterDIIS=0;
        // The reused triplet solution loses stability near 3 angstrom.
        // A fresh start can go through a higher saddle before descending.
        m.alphaElectrons=9;
        m.betaElectrons=7;
        uhf.reuseDensity=true;
        for (int k=0;k<4;++k) {
            const double x=(2.7+.1*k)/(2.*Bohr);
            m.atoms[0].SetPosition({-x,0,0});
            m.atoms[1].SetPosition({ x,0,0});
            m.Init();
            uhf.Init(&m);
            const double e=uhf.CalculateStable();
            require(uhf.converged && (k!=3 || e < -149.51741),
                "Stretched O2 scan failed to reach a lower stable state.");
        }
        // An early joint spin fit here can select a higher local minimum.
        uhf.reuseDensity=false;
        boron.atoms[0].SetPosition({-.6/Bohr,0,0});
        boron.atoms[1].SetPosition({ .6/Bohr,0,0});
        boron.Init();
        uhf.Init(&boron);
        const double shortBond=uhf.CalculateStable();
        require(uhf.converged && std::abs(shortBond+48.3402240958)<1.e-8,
            "Joint DIIS changed the short-bond triplet B2 solution.");
        const double expected[]={-48.3540791991,-48.3464317392,-48.3394014276};
        for (int k=0;k<3;++k) {
            const double x=(2.1+.05*k)/(2.*Bohr);
            boron.atoms[0].SetPosition({-x,0,0});
            boron.atoms[1].SetPosition({ x,0,0});
            boron.Init();
            uhf.reuseDensity=k>0;
            uhf.Init(&boron);
            const double e=uhf.CalculateStable();
            require(uhf.converged && std::abs(e-expected[k])<1.e-8,
                "Triplet B2 failed to converge from a fresh or reused density.");
        }
    }

    void checkMolecularReferences(const Chemistry::Basis& basis)
    {
        // Use the startup profile defaults, including zero extra steps.
        // This start can converge on a higher RHF saddle.
        auto s=geometry(basis,"2\nN2\nN 0 0 0\nN 0 0 2.5\n");
        s.initialGuess=1.75;
        s.mixing=.3;
        for (const Vector3d& axis : {Vector3d{1,0,0},Vector3d{0,1,0},Vector3d{0,0,1},
                                    Vector3d{1,1,0},Vector3d{1,1,1},Vector3d{1,2,3}}) {
            const Vector3d end=2.5*axis.normalized();
            s.molecule.atoms[1].SetPosition({end.x(),end.y(),end.z()});
            const auto optimum=OptimizeGeometry(s);
            const auto& x=optimum.point.coordinates;
            require(optimum.converged && std::abs((x.tail<3>()-x.head<3>()).norm()-2.14266815)<2.e-5 &&
                std::abs(optimum.point.totalHartree+107.50065426)<1.e-7,
                "Rotating N2 selected an unstable molecular reference.");
        }
        auto oxygen=geometry(basis,"2\nO2\nO 0 0 0\nO 2.3 0 0\n");
        oxygen.initialGuess=0.;
        oxygen.mixing=.5;
        for (bool orthogonal : {false,true}) {
            oxygen.useOrthonormalBasis=orthogonal;
            const auto p=EvaluateSurface(oxygen,CoordinatesBohr(oxygen.molecule));
            require(std::abs(p.totalHartree+147.5515226852)<1.e-8,
                "RHF oxygen saddle survived the stability check.");
        }
        // The symmetric UHF starting density is stationary at stretched
        // H2. Opposite alpha and beta rotations must lower its energy.
        auto stretched=geometry(basis,"2\nH2\nH 0 0 0\nH 0 0 4\n");
        stretched.addAsymmetry=false;
        const auto x=CoordinatesBohr(stretched.molecule);
        const double rhf=EvaluateSurface(stretched,x).totalHartree;
        stretched.restricted=false;
        require(EvaluateSurface(stretched,x).totalHartree<rhf-.1,
            "Stretched H2 retained the spin-symmetric saddle in UHF.");
        // Interrupt the first physical step after breaking spin symmetry.
        // A cancelled restart must report its latest estimate, without
        // marking that unconverged estimate as a stable reference.
        struct InterruptedUHF : UnrestrictedHartreeFock {
            double Step(int iter) override
            {
                const double change=UnrestrictedHartreeFock::Step(iter);
                if (!UseDIIS && (DensityMatrixPlus-DensityMatrixMinus).norm()>.01)
                    terminate=true;
                return change;
            }
        } interrupted;
        interrupted.normalIterAfterDIIS=0;
        interrupted.addAsymmetry=false;
        interrupted.Init(&stretched.molecule);
        const double estimate=interrupted.CalculateStable();
        require(interrupted.terminate && !interrupted.converged && interrupted.UseDIIS &&
            estimate==interrupted.GetTotalEnergy() && std::isfinite(estimate),
            "Interrupted stability restart returned a stale energy or SCF status.");

        auto invalid=stretched.molecule;
        invalid.alphaElectrons=3;
        UnrestrictedHartreeFock uhf;
        reject([&]{uhf.Init(&invalid);});

        auto lih=geometry(basis,"2\nLiH\nLi 0 0 0\nH 0 0 1.66\n");
        lih.initialGuess=0.;
        lih.mixing=.5;
        lih.seedFromAnchor=true;
        const auto fit=OptimizeGeometry(lih);
        require(fit.converged && fit.history.back().maxGradient<1.e-5 &&
            std::abs(fit.point.totalHartree+7.8633821289)<1.e-8, "Warm-start LiH line search failed.");

        RestrictedHartreeFock hf;
        hf.normalIterAfterDIIS=0;
        hf.Init(&lih.molecule);
        std::atomic_bool stop{true};
        auto& table=hf.integralsRepository;
        table.CalculateElectronElectronIntegrals(&stop);
        bool rejected=false;
        try { table.GetSpatialIntegrals(); }
        catch (const std::logic_error&) { rejected=true; }
        require(rejected,"Cancelled integral evaluation exposed a partial table.");
        hf.Init(&lih.molecule);
        hf.CalculateStable();
        require(hf.converged,"Could not restart after cancelling the AO integral calculation.");
    }

    void checkOpenShellContinuity(const Chemistry::Basis& basis, const std::filesystem::path& directory)
    {
        // A slow cold solve used to select a higher local minimum when
        // oxygen was listed first. Reinitialize the solver to check that
        // the cached Fock terms always belong to the current geometry.
        UnrestrictedHartreeFock hf;
        hf.addAsymmetry=false;
        hf.initGuess=1.75;
        hf.alpha=.3;
        hf.normalIterAfterDIIS=0;
        auto checkCold=[&](const Chemistry::Basis& b,const char* xyz,double distance,double expected) {
            auto m=geometry(b,xyz).molecule;
            const double x=distance/(2.*Bohr);
            m.atoms[0].SetPosition({-x,0,0});
            m.atoms[1].SetPosition({ x,0,0});
            m.alphaElectrons=8;
            m.betaElectrons=7;
            m.Init();
            hf.Init(&m);
            const double e=hf.CalculateStable();
            require(hf.converged && std::abs(e-expected)<1.e-8,
                "Heteronuclear cold start selected the higher UHF state.");
        };
        checkCold(basis,"2\nNO\nN 0 0 0\nO 1 0 0\n",1.66,-127.52092101203);
        checkCold(basis,"2\nON\nO 0 0 0\nN 1 0 0\n",1.66,-127.52092101203);
        // Keep the solution reached by the original strong-bias retry.
        checkCold(basis,"2\nCF\nC 0 0 0\nF 1 0 0\n",2.3,-135.18943343208);

        // At long bonds a stationary NO solution can be about .1 Eh above
        // the one reached by scanning outwards. Check both atom orders.
        Chemistry::Basis split;
        split.Load((directory/"6-31g.1.nw").string());
        checkCold(split,"2\nNO\nN 0 0 0\nO 1 0 0\n",2.,-129.15431616552);
        checkCold(split,"2\nON\nO 0 0 0\nN 1 0 0\n",2.05,-129.15614725665);

        // A tilted 50-AO molecule overflows the sparse cache. Compare the
        // pair-symmetric table against a direct build on nonsymmetric inputs.
        struct TiltedUHF : UnrestrictedHartreeFock {
            void checkFock() const
            {
                const int n=numberOfOrbitals;
                Eigen::MatrixXd up(n,n),down(n,n),a,b,c,d;
                for (int i=0;i<n;++i)
                    for (int j=0;j<n;++j) {
                        up(i,j)=((i+3*j)%7-3)*.125;
                        down(i,j)=((2*i-j)%5)*.0625;
                    }
                BuildSCFFock(1,up,a,&down,&b);
                BuildSCFFock(slowSCF,up,c,&down,&d);
                require((a-c).norm()+(b-d).norm()<1.e-10,"Cached UHF Fock build changed a spin channel.");
            }
        } tilted;
        Chemistry::Basis aug;
        aug.Load((directory/"aug-cc-pvdz.1.nw").string());
        auto no=geometry(aug,"2\nNO\nN 0 0 0\nO .6 1 1.4\n").molecule;
        no.alphaElectrons=8;
        no.betaElectrons=7;
        tilted.Init(&no);
        tilted.checkFock();

        auto cn=geometry(basis,"2\nCN\nC 0 0 0\nN 0 0 2\n");
        cn.molecule.atoms[1].SetPosition({0,0,1.16/Bohr});
        cn.restricted=false;
        cn.mixing=.3;
        cn.initialGuess=1.75;
        cn.addAsymmetry=false;
        // A cold SCF can jump to a higher solution at about 1.21 angstrom.
        // Re-evaluating the gradient should recover the same stationary point.
        const auto fit=OptimizeGeometry(cn);
        require(fit.converged && fit.history.back().maxGradient<1.e-5 &&
            std::abs(fit.point.totalHartree+91.02639015672)<1.e-8 &&
            std::abs((fit.point.coordinates.tail<3>()-fit.point.coordinates.head<3>()).norm()*Bohr-1.23455255)<1.e-5,
            "CN line search lost the lower UHF solution.");
        const auto repeated=Differentiate(cn,fit.point,{});
        require((repeated.gradient-fit.gradient).norm()<1.e-7 && repeated.center.stateOverlap>=cn.minimumOverlap,
            "CN analytical derivatives lost the accepted UHF state.");

        auto ch=geometry(basis,"2\nCH\nC 0 0 0\nH 0 0 2\n");
        ch.restricted=false;
        ch.molecule.atoms[1].SetPosition({0,0,1.12/Bohr});
        const auto point=EvaluateSurface(ch,CoordinatesBohr(ch.molecule));
        // CH has a transverse dipole that rotates with its degenerate
        // electronic state. No unique analytical dipole Jacobian exists.
        require(point.dipole.head<2>().norm()>.04,"Missing transverse UHF dipole in CH.");
        DerivativeRequest r;
        r.hessian=r.dipoleJacobian=Method::Analytical;
        bool ambiguous=false;
        try { Differentiate(ch,point,r); }
        catch (const std::runtime_error& e) {
            ambiguous=std::string(e.what()).find("Ambiguous dipole")!=std::string::npos;
        }
        require(ambiguous,"CH analytical dipole ambiguity was not diagnosed.");
        r.dipoleJacobian=Method::Numerical;
        const auto mixed=Differentiate(ch,point,r);
        require(mixed.minimumStateOverlap>.99 && mixed.hessian.allFinite() &&
            std::abs(mixed.dipoleJacobian(2,5)+.17173)<1.e-4,
            "CH numerical dipole with analytical Hessian failed.");
    }

    void checkHydrogen(SurfaceSpec s)
    {
        const auto x=CoordinatesBohr(s.molecule);
        const auto center=EvaluateSurface(s,x);
        require(std::abs(center.totalHartree+1.116714325063)<1.e-10,"Incorrect H2 energy.");
        auto moved=x;
        moved[5]=1.7;
        const auto anchored=DifferentiateTrial(s,moved,center,{});
        DerivativeRequest r;
        r.extrapolate=true;
        const auto again=Differentiate(s,anchored.center,r);
        require(anchored.evaluations==1 && anchored.center.stateOverlap<.999 &&
            again.minimumStateOverlap==anchored.center.stateOverlap &&
            !again.gradientSensitivity &&
            (again.gradient-anchored.gradient).norm()<1.e-9,
            "Re-evaluating the gradient lost the incoming state overlap.");
        // Independent reference values from the normalized H2 bonding orbital.
        const double g[]={.02842840984,.02844764653,.02845245547};
        const double h[]={.48203660861,.48200546841,.48199768362};
        r.extrapolate=false;
        r.gradient=r.hessian=r.dipoleJacobian=Method::Numerical;
        for (int i=0; i<3; ++i) {
            r.step=.01/(1<<i);
            const auto v=Differentiate(s,center,r);
            require(!v.gradientSensitivity && !v.hessianSensitivity && !v.dipoleSensitivity,
                "A single numerical step cannot estimate step sensitivity.");
            require(v.evaluations==72 && std::abs(v.gradient[5]-g[i])<1.e-9 &&
                std::abs(v.hessian(5,5)-h[i])<1.e-7 && v.dipoleJacobian.norm()<1.e-8,
                "H2 finite difference benchmark or axial solve reuse.");
        }
        r.step=.005;
        r.extrapolate=true;
        r.gradient=r.hessian=r.dipoleJacobian=Method::Compare;
        auto a=Differentiate(s,x,r);
        require(a.evaluations==145 && std::abs(a.gradient[5]-.02845405843)<1.e-9 &&
            std::abs(a.hessian(5,5)-.48199508871)<1.e-8 &&
            a.gradientComparison->maximum<1.e-8 && a.hessianComparison->maximum<1.e-7 &&
            a.dipoleComparison->maximum<1.e-7 && a.gradientComparison->fine.size()==6 &&
            std::abs(a.gradientComparison->coarse(5,0)-g[1])<1.e-9 &&
            a.gradientComparison->rms<=a.gradientComparison->maximum && a.gradientParts &&
            (a.gradientParts->core+a.gradientParts->eri+a.gradientParts->pulay+
                a.gradientParts->nuclear-a.gradient).norm()<1.e-11,
            "H2 analytical versus numerical comparison.");
        s.seedFromAnchor=true;
        s.useOrthonormalBasis=true;
        r.hessian=Method::GradientDifference;
        auto b=Differentiate(s,x,r);
        require(b.evaluations==25 && (a.hessian-b.hessian).norm()<1.e-7 &&
            b.hessianSensitivity && b.hessianSensitivity->maximum>1.e-7 &&
            b.hessianSensitivity->rms>0. && !b.hessianComparison &&
            b.hessianAsymmetry<1.e-7 && (a.gradient-b.gradient).norm()<1.e-9,
            "H2 Hessian from analytical gradients.");
        s.restricted=false;
        s.addAsymmetry=false;
        r.hessian=Method::None;
        auto uhf=Differentiate(s,x,r);
        require((a.gradient-uhf.gradient).norm()<1.e-8,"Closed-shell UHF gradient limit.");
        s.molecule.betaElectrons=0;
        r.hessian=Method::Compare;
        auto ion=Differentiate(s,x,r);
        require(ion.gradientComparison->maximum<1.e-7 && ion.hessianComparison->maximum<1.e-6 &&
            ion.dipoleComparison->maximum<1.e-6 &&
            (ion.dipoleJacobian.leftCols(3)+ion.dipoleJacobian.rightCols(3)-
                Eigen::Matrix3d::Identity()).norm()<1.e-8,"H2+ response or dipole translation sum.");
        std::cout<<"H2 max gradient and Hessian differences "<<a.gradientComparison->maximum
            <<" "<<a.hessianComparison->maximum<<"\n";
    }

    void checkCartesian(SurfaceSpec s)
    {
        auto x=CoordinatesBohr(s.molecule);
        DerivativeRequest r;
        r.extrapolate=true;
        r.gradient=r.hessian=r.dipoleJacobian=Method::Compare;
        const auto a=Differentiate(s,x,r);
        require(a.gradientComparison->maximum<1.e-6 && a.hessianComparison->maximum<1.e-5 &&
            a.dipoleComparison->maximum<1.e-5,"Cartesian energy versus response derivatives.");
        checkSensitivity(a.gradientSensitivity,a.gradientComparison->coarse,a.gradientComparison->fine);
        checkSensitivity(a.hessianSensitivity,a.hessianComparison->coarse,a.hessianComparison->fine);
        checkSensitivity(a.dipoleSensitivity,a.dipoleComparison->coarse,a.dipoleComparison->fine);
        Vector3d sum=Vector3d::Zero(), torque=Vector3d::Zero();
        const Eigen::Matrix3d rotation=Eigen::AngleAxisd(.83,Vector3d(1.,.2,.7).normalized()).toRotationMatrix();
        for (int i=0; i<x.size(); i+=3) {
            const Vector3d g=a.gradient.segment<3>(i);
            sum+=g;
            torque+=x.segment<3>(i).cross(g);
            x.segment<3>(i)=(rotation*x.segment<3>(i)+Vector3d(.4,-1.3,.16)).eval();
        }
        require(sum.norm()<1.e-7 && torque.norm()<1.e-7,"Net force or torque in zero field.");
        r.hessian=r.dipoleJacobian=Method::None;
        s.useOrthonormalBasis=true;
        s.seedFromAnchor=true;
        auto b=Differentiate(s,x,r);
        require(b.gradientSensitivity && !b.hessianSensitivity && !b.dipoleSensitivity,
            "Step sensitivity reported for omitted derivatives.");
        require(std::abs(a.center.totalHartree-b.center.totalHartree)<1.e-8 &&
            b.gradientComparison->maximum<1.e-6,"Rigid motion, SCF metric or warm-start mismatch.");
        for (int i=0; i<x.size(); i+=3)
            require((rotation*a.gradient.segment<3>(i)-b.gradient.segment<3>(i)).norm()<1.e-7,
                "Cartesian gradient rotation covariance.");
        std::cout<<"Cartesian comparison "<<a.gradientComparison->maximum<<" "
            <<a.hessianComparison->maximum<<" "<<a.dipoleComparison->maximum<<"\n";
    }

    void compareMinima(SurfaceSpec s)
    {
        s.seedFromAnchor=true;
        OptimizationOptions o;
        const auto analytical=OptimizeGeometry(s,o);
        o.gradient=Method::Numerical;
        const auto numerical=OptimizeGeometry(s,o);
        require(analytical.converged && numerical.converged &&
            analytical.history.back().maxGradient<o.gradientTolerance &&
            numerical.history.back().maxGradient<o.gradientTolerance &&
            std::abs(analytical.point.totalHartree-numerical.point.totalHartree)<1.e-8,
            "Geometry optimization or agreement between gradient providers.");
        for (const auto* solution : {&analytical,&numerical}) {
            const auto& last=solution->history.back();
            require(last.maxDisplacement<=o.stepTolerance || std::abs(last.energyChange)<=o.energyTolerance,
                "Optimizer converged on a predicted step instead of a measured displacement or energy change.");
        }
        require(analytical.evaluations==analytical.history.size()+analytical.rejectedSteps,
            "Analytical geometry optimization repeated a trial solve.");
        const auto& a=analytical.point.coordinates;
        const auto& b=numerical.point.coordinates;
        for (int i=3; i<a.size(); i+=3) for (int j=0; j<i; j+=3)
            require(std::abs((a.segment<3>(i)-a.segment<3>(j)).norm()-
                (b.segment<3>(i)-b.segment<3>(j)).norm())<1.e-5,"Different optimized internal geometry.");
        if (a.size()==6) require(std::abs((a.tail<3>()-a.head<3>()).norm()-1.34591936)<1.e-5 &&
            std::abs(analytical.point.totalHartree+1.11750588512)<1.e-9,"Incorrect H2 minimum.");
        for (size_t j=1; j<analytical.history.size(); ++j)
            require(analytical.history[j].energyChange<=0. &&
                analytical.history[j].maxDisplacement<=o.stepLimit+1.e-12,"Invalid BFGS acceptance.");
    }

    void checkPreconditioner(const Chemistry::Basis& small, const std::filesystem::path& directory)
    {
        Chemistry::Basis target;
        target.Load((directory/"3-21g.1.nw").string());
        auto s=geometry(target,"3\nwater\nO .1 0 0\nH 1.2 1.1 .2\nH -1.6 1.0 0\n");
        s.molecule.spherical=true;
        s.seedFromAnchor=true;
        const auto plain=OptimizeGeometry(s);
        OptimizationOptions o;
        o.preconditionerBasis=&small;
        const auto fit=OptimizeGeometry(s,o);
        require(plain.converged && !plain.preconditioned && fit.converged && fit.preconditioned &&
            fit.preconditionerDiagnostic.empty() && fit.evaluations<plain.evaluations &&
            fit.evaluations==fit.history.size()+fit.rejectedSteps &&
            std::abs(fit.point.totalHartree-plain.point.totalHartree)<1.e-9,
            "RHF starting Hessian failed to accelerate the distorted water optimization.");
        const auto& a=fit.point.coordinates;
        const auto& b=plain.point.coordinates;
        for (int i=3;i<a.size();i+=3) for (int j=0;j<i;j+=3)
            require(std::abs((a.segment<3>(i)-a.segment<3>(j)).norm()-
                (b.segment<3>(i)-b.segment<3>(j)).norm())<1.e-5,"Preconditioning changed water geometry.");
        auto stationary=s;
        stationary.molecule=MoleculeAt(s,fit.point);
        const auto done=OptimizeGeometry(stationary,o);
        require(done.converged && !done.preconditioned && done.evaluations==1,
            "An already stationary geometry should skip the starting Hessian.");

        Chemistry::Basis missing;
        o.preconditionerBasis=&missing;
        o.maxIterations=1;
        const auto fallback=OptimizeGeometry(s,o);
        require(!fallback.preconditioned && !fallback.preconditionerDiagnostic.empty() &&
            fallback.history.size()==2 && fallback.point.coordinates.isApprox(plain.history[1].coordinates),
            "Missing auxiliary basis did not restore the ordinary BFGS step.");

        // Simulate allocation failure when the auxiliary RHF surface copies
        // its progress callback. The target surface must stay usable.
        struct FailHessianCopy {
            bool armed=false;
            FailHessianCopy()=default;
            FailHessianCopy(const FailHessianCopy& other) {
                if (other.armed) throw std::bad_alloc();
            }
            void operator()(const std::string& stage,size_t,size_t) {
                armed=stage.find("starting Hessian")!=std::string::npos;
            }
        };
        s.progress=FailHessianCopy{};
        o.preconditionerBasis=&small;
        const auto exhausted=OptimizeGeometry(s,o);
        require(!exhausted.preconditioned && exhausted.preconditionerDiagnostic.find("memory")!=std::string::npos &&
            exhausted.history.size()==2 && exhausted.point.coordinates.isApprox(plain.history[1].coordinates),
            "Auxiliary allocation failure did not restore the ordinary BFGS step.");

        std::atomic_bool stop{false};
        s.progress=[&](const std::string&,size_t,size_t) { stop=true; };
        const auto stopped=OptimizeGeometry(s,o,&stop);
        require(stop && !stopped.converged && stopped.preconditionerDiagnostic.empty() &&
            stopped.history.size()==1 && stopped.rejectedSteps==0 &&
            stopped.diagnostic.find("cancelled")!=std::string::npos,"Cancellation during BFGS initialization.");
    }

    void checkRollback(SurfaceSpec s)
    {
        OptimizationOptions o;
        o.maxTrials=1;
        s.minimumOverlap=.999999999;
        const auto rejected=OptimizeGeometry(s,o);
        require(!rejected.converged && rejected.rejectedSteps==1 &&
            rejected.point.coordinates==CoordinatesBohr(s.molecule),"Failed trial modified accepted state.");
        s.minimumOverlap=.5;
        std::atomic_bool stop{false};
        o.progress=[&](const OptimizationStep&) { stop=true; };
        const auto stopped=OptimizeGeometry(s,o,&stop);
        require(!stopped.converged && stopped.history.size()==1,"Cancellation modified the accepted point.");
        s.molecule=MoleculeAt(s,stopped.point.coordinates);
        require(OptimizeGeometry(s).converged,"Could not restart a cancelled optimization.");
    }

    void checkCorrelated(SurfaceSpec h2, SurfaceSpec lih)
    {
        const auto x=CoordinatesBohr(h2.molecule);
        h2.method=PostHFMethod::MP2;
        auto mp=EvaluateSurface(h2,x);
        require(mp.totalHartree<mp.referenceHartree && mp.dipoleSource==DipoleSource::Unavailable,
            "Incorrect MP2 surface or unlabelled HF property.");
        reject([&]{Differentiate(h2,mp,{});});
        DerivativeRequest r;
        r.gradient=r.dipoleJacobian=Method::Numerical;
        reject([&]{Differentiate(h2,mp,r);});
        h2.allowReferenceDipole=true;
        r.hessian=Method::Numerical;
        reject([&]{MoleculeAt(h2,mp);});
        auto diff=Differentiate(h2,mp,r);
        require(diff.evaluations==73 && diff.center.dipoleSource==DipoleSource::ReferenceHF &&
            std::abs(diff.gradient[5]-.02844764653)>1.e-4,"MP2 missing at displaced points.");
        // MP2 has no analytical comparison route. Check the diagnostics
        // against independent full and half steps on the same reference.
        r.extrapolate=true;
        const auto both=Differentiate(h2,diff.center,r);
        r.extrapolate=false;
        r.step*=.5;
        const auto half=Differentiate(h2,diff.center,r);
        require(both.evaluations==144 && !both.gradientComparison && !both.hessianComparison &&
            !both.dipoleComparison,"Step diagnostics repeated solves or assumed an analytical reference.");
        checkSensitivity(both.gradientSensitivity,diff.gradient,half.gradient);
        checkSensitivity(both.hessianSensitivity,diff.hessian,half.hessian);
        checkSensitivity(both.dipoleSensitivity,diff.dipoleJacobian,half.dipoleJacobian);
        h2.method=PostHFMethod::FCI;
        auto ci=EvaluateSurface(h2,x);
        require(std::abs(ci.totalHartree+1.137275943617)<1.e-9 && ci.dipole.norm()<1.e-9 &&
            ci.dipoleSource==DipoleSource::CI,"FCI surface total or dipole.");
        auto dormant=h2;
        dormant.ci.active={1};
        dormant.ci.correction=MRPT2Method::StronglyContractedNEVPT2;
        require(std::abs(EvaluateSurface(dormant,x,&ci).totalHartree-ci.totalHartree)<1.e-10,
            "Dormant CAS settings changed an FCI trial.");
        // For two electrons CCSD is exact in this basis and triples vanish.
        for (auto method : {PostHFMethod::CCSD,PostHFMethod::CCSD_T}) {
            h2.method=method;
            require(std::abs(EvaluateSurface(h2,x).totalHartree-ci.totalHartree)<1.e-8,
                "Two-electron CC surface total.");
        }
        h2.method=PostHFMethod::FCI;
        h2.quantity=CIScanQuantity::Gap;
        reject([&]{EvaluateSurface(h2,x);});

        lih.method=PostHFMethod::CASSCF;
        lih.quantity=CIScanQuantity::ExcitedTotal;
        lih.ci.inactive={0};
        lih.ci.active={1,2};
        lih.ci.weights={1.,1.};
        VectorXd z=CoordinatesBohr(lih.molecule);
        const auto initial=EvaluateSurface(lih,z);
        auto changed=lih;
        changed.ci.weights={1.};
        DerivativeRequest reuse;
        reuse.gradient=Method::None;
        reject([&]{Differentiate(changed,initial,reuse);});
        z[5]=3.1;
        auto plus=EvaluateSurface(lih,z,&initial);
        z[5]=0.;
        reject([&]{EvaluateSurface(lih,z,&initial);});
        z[5]=2.9;
        auto minus=EvaluateSurface(lih,z,&initial);
        auto repeatMinus=EvaluateSurface(lih,z,&initial);
        z[5]=3.1;
        auto repeatPlus=EvaluateSurface(lih,z,&initial);
        require(std::abs(initial.totalHartree+7.725588466719)<3.e-7 &&
            std::abs(plus.gapHartree-(7.853203247505-7.726957978916))<3.e-7 &&
            plus.transitionDipole.dot(initial.transitionDipole)>0. &&
            (plus.transitionDipole-repeatPlus.transitionDipole).norm()<1.e-10 &&
            std::abs(minus.totalHartree-repeatMinus.totalHartree)<1.e-10 &&
            (plus.dipole-repeatPlus.dipole).norm()<1.e-10 &&
            (plus.dipole-plus.transitionDipole).norm()>.1,
            "SA-CASSCF tracking, rejected trials or signed moments.");
        lih.allowReferenceDipole=true;
        lih.ci.correction=MRPT2Method::StronglyContractedNEVPT2;
        z[5]=3.;
        const auto corrected=EvaluateSurface(lih,z);
        lih.quantity=CIScanQuantity::GroundTotal;
        const auto ground=EvaluateSurface(lih,z);
        require(std::abs(corrected.gapHartree-.131952020217)<1.e-6 &&
            std::abs(corrected.totalHartree-corrected.gapHartree-ground.totalHartree)<1.e-8 &&
            corrected.dipoleSource==DipoleSource::ParentCI && ground.dipoleSource==DipoleSource::ParentCI,
            "Ground and tracked excited SC-NEVPT2 surface corrections or dipole labels.");
    }

    void correlatedDipoles(const Chemistry::Basis& basis)
    {
        // Two electrons make CCSD exact. Use the independent FCI density
        // for an off-axis polar ion, including the sign and nuclear term.
        std::istringstream input("2\nHeH+\nHe .1 -.2 .3\nH .7 .6 1.5\n");
        SurfaceSpec s;
        s.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr,1,1);
        const auto x=CoordinatesBohr(s.molecule);
        DerivativeRequest r;
        r.gradient=Method::None;
        r.dipoleJacobian=Method::Numerical;
        s.method=PostHFMethod::FCI;
        const auto exact=Differentiate(s,x,r);
        s.dipoleMethod=DipoleMethod::FiniteField;
        reject([&]{ ValidateDerivativeRequest(s,r); });
        s.method=PostHFMethod::CCSD;
        for (double step : {0.,-1.e-3,1.e-16,.1,std::numeric_limits<double>::quiet_NaN()}) {
            s.fieldStep=step;
            reject([&]{ EvaluateSurface(s,x); });
        }
        s.fieldStep=.002;
        const auto cc=Differentiate(s,x,r);
        const auto jacError=(cc.dipoleJacobian-exact.dipoleJacobian).norm();
        const auto muError=(cc.center.dipole-exact.center.dipole).norm();
        std::cout<<"CCSD field vs FCI density, dipole and Jacobian "<<muError<<" "<<jacError<<"\n";
        require(cc.center.dipoleSource==DipoleSource::FiniteField &&
            muError<2.e-6 && jacError<2.e-5 && std::abs(cc.center.totalHartree-exact.center.totalHartree)<1.e-8,
            "Field derivatives of CCSD did not reproduce FCI.");
        require(cc.evaluations==13 && cc.field.evaluations==13*12 && cc.field.minimumOverlap>.99 &&
            cc.field.maxResidual<1.e-6 && cc.field.maximumChange>0. && cc.field.maximumChange<1.e-4 &&
            s.molecule.ElectricField.Length()==0., "Missing field diagnostics or leaked applied field.");
        s.fieldStep*=.5;
        DerivativeRequest none;
        none.gradient=Method::None;
        reject([&]{MoleculeAt(s,cc.center);});
        const auto smaller=Differentiate(s,cc.center,none);
        require(smaller.evaluations==1 && smaller.field.evaluations==12 &&
            smaller.field.maximumChange<.4*cc.center.field.maximumChange &&
            (smaller.center.dipole-cc.center.dipole).norm()<1.e-6,"Field-step refinement or stale dipole.");
        s.method=PostHFMethod::CCSD_T;
        s.restricted=false;
        s.addAsymmetry=false;
        s.allowReferenceDipole=true;
        const Vector3d shift(.14,-.27,.35);
        VectorXd translated=x;
        translated.head<3>()+=shift;
        translated.tail<3>()+=shift;
        const auto triples=EvaluateSurface(s,translated);
        require(triples.dipoleSource==DipoleSource::FiniteField &&
            (triples.dipole-exact.center.dipole-shift).norm()<2.e-6,
            "UHF CCSD(T) dipole sign, origin dependence or parent fallback.");
        s.dipoleMethod=DipoleMethod::RelaxedMP2;
        reject([&]{ EvaluateSurface(s,x); });
        s.method=PostHFMethod::MP2;
        s.restricted=true;
        const auto relaxed=Differentiate(s,x,r);
        s.dipoleMethod=DipoleMethod::FiniteField;
        s.allowReferenceDipole=false;
        reject([&]{MoleculeAt(s,relaxed.center);});
        r.hessian=Method::Numerical;
        const auto field=Differentiate(s,relaxed.center,r);
        require(relaxed.center.dipoleSource==DipoleSource::RelaxedMP2 && !relaxed.field.evaluations &&
            field.evaluations==73 && field.field.evaluations==13*12 &&
            (relaxed.center.dipole-field.center.dipole).norm()<2.e-6 &&
            (relaxed.dipoleJacobian-field.dipoleJacobian).norm()<2.e-5 &&
            std::abs(relaxed.center.totalHartree-field.center.totalHartree)<1.e-10,
            "MP2 correlated dipole, numerical Jacobian or mixed displacement cost.");
        s.dipoleMethod=DipoleMethod::Default;
        s.allowReferenceDipole=true;
        const auto parent=Differentiate(s,field.center,none);
        require(parent.evaluations==1 && !parent.field.evaluations &&
            parent.center.dipoleSource==DipoleSource::ReferenceHF &&
            (parent.center.dipole-field.center.dipole).norm()>1.e-5,
            "Changing to the parent HF dipole reused a stale correlated moment.");
        s.dipoleMethod=DipoleMethod::FiniteField;
        s.minimumOverlap=1.;
        reject([&]{ EvaluateSurface(s,x); });
        reject([&]{ Differentiate(s,field.center,none); });
    }

    void triplesDipole(SurfaceSpec lih)
    {
        // Unlike the two-electron case, LiH has a nonzero (T) contribution.
        // Difference the correction alone with independently converged SCFs.
        auto correction=[&](double field) {
            auto m=lih.molecule;
            m.ElectricField.Z=field;
            RestrictedHartreeFock ref;
            ref.normalIterAfterDIIS=0;
            ref.Init(&m);
            ref.Calculate();
            require(ref.converged,"LiH field reference failed.");
            SpinOrbitalCCSD cc(ref);
            cc.solve();
            return cc.triplesCorrection();
        };
        auto derivative=[&](double h) { return (correction(-h)-correction(h))/(2.*h); };
        const double expected=(4.*derivative(.0002)-derivative(.0004))/3.;
        lih.dipoleMethod=DipoleMethod::FiniteField;
        lih.method=PostHFMethod::CCSD;
        const auto x=CoordinatesBohr(lih.molecule);
        const auto cc=EvaluateSurface(lih,x);
        lih.method=PostHFMethod::CCSD_T;
        const auto triples=EvaluateSurface(lih,x);
        const double actual=triples.dipole.z()-cc.dipole.z();
        std::cout<<"LiH triples dipole contribution "<<actual<<" vs "<<expected<<"\n";
        require(std::abs(expected)>1.e-5 && std::abs(actual-expected)<2.e-8,
            "The field dipole lost the triples contribution.");
    }

    void scalarSurface(SurfaceSpec s)
    {
        const auto x=CoordinatesBohr(s.molecule);
        for (bool ci : {false,true}) {
            if (ci) s.method=PostHFMethod::FCI;
            s.scalarCorrection=false;
            auto parent=EvaluateSurface(s,x);
            s.scalarCorrection=true;
            auto result=EvaluateSurface(s,x);
            require(result.massVelocity<0. && result.darwin>0. &&
                std::abs(parent.totalHartree+result.massVelocity+result.darwin-result.totalHartree)<1.e-10 &&
                result.dipoleSource==DipoleSource::Unavailable,
                "Scalar correction or parent-dipole labelling on a structural surface.");
            reject([&]{Differentiate(s,result,{});});
            DerivativeRequest r;
            r.gradient=Method::Numerical;
            auto fd=Differentiate(s,result,r);
            auto displaced=x;
            displaced[5]+=r.step;
            auto p=EvaluateSurface(s,displaced);
            displaced[5]-=2.*r.step;
            auto m=EvaluateSurface(s,displaced);
            require(std::abs(fd.gradient[5]-(p.totalHartree-m.totalHartree)/(2.*r.step))<1.e-8,
                "Inconsistent scalar surface at a displacement.");
        }
    }

    void relaxation(SurfaceSpec s)
    {
        s.seedFromAnchor=true;
        const auto x=CoordinatesBohr(s.molecule);
        for (bool ci : {false,true}) {
            s.method=ci ? PostHFMethod::CASCI : PostHFMethod::CIS;
            OptimizationOptions o;
            if (ci) {
                s.quantity=CIScanQuantity::ExcitedTotal;
                s.ci.inactive={0};
                s.ci.active={1,2};
                o.gradient=Method::Numerical;
            }
            const auto anchor=EvaluateSurface(s,x);
            const auto p=CalculateRelaxation(s,o,nullptr,{},&anchor,8,false,ci);
            auto incompatible=s;
            std::swap(incompatible.molecule.atoms[0],incompatible.molecule.atoms[1]);
            reject([&]{ReweightRelaxation(incompatible,p,p.groundModes.massesU);});
            const auto& g=p.ground.point;
            const auto& e=p.excited.point;
            require(p.ground.converged && p.excited.converged && p.lines.size()==9 &&
                p.gaps.zeroZero && p.gaps.relaxation>0. && p.gaps.absorption>p.gaps.adiabatic &&
                p.gaps.adiabatic>p.gaps.emission && std::abs(p.gaps.emission-e.gapHartree)<1.e-10 &&
                std::abs(p.gaps.absorption-p.excitedAtGround.gapHartree)<1.e-7 &&
                std::abs(*p.gaps.zeroZero-p.gaps.adiabatic-p.excitedModes.zpeHartree+
                    p.groundModes.zpeHartree)<1.e-10 && p.factors.has_value()==ci &&
                p.transform.has_value()==ci && p.displacement.huangRhys[0]>0.,
                "Relaxation state, energy differences, ZPE or vibrational lines.");
            // Frozen STO-3G regression. Independently re-evaluate both lower and
            // upper states at the final geometry to check the surface mapping.
            const Eigen::Vector4d expected=ci ?
                Eigen::Vector4d(-7.863608465975,-7.704271561079,-7.855397887214,-7.709403423499) :
                Eigen::Vector4d(-7.863382128911,-7.694232368093,-7.859289884740,-7.697078507722);
            const Eigen::Vector4d actual(g.totalHartree,p.excitedAtGround.totalHartree,
                p.groundAtExcitedHartree,e.totalHartree);
            auto lower=s;
            if (!ci) lower.method.reset();
            lower.quantity=CIScanQuantity::GroundTotal;
            require((actual-expected).cwiseAbs().maxCoeff()<1.e-6 &&
                std::abs(EvaluateSurface(lower,e.coordinates).totalHartree-actual[2])<1.e-8 &&
                std::abs(EvaluateSurface(s,e.coordinates,&anchor).totalHartree-actual[3])<1.e-8,
                "LiH four-energy relaxation regression.");
            std::cout<<"LiH "<<(ci ? "CASCI" : "CIS")<<" 0-0 energy "<<*p.gaps.zeroZero<<" hartree\n";
        }
    }
}

void runStructureTests(const std::filesystem::path& sto)
{
    Chemistry::Basis basis;
    basis.Load(sto.string());
    auto h2=geometry(basis,"2\nH2\nH 0 0 0\nH 0 0 1.4\n");
    const auto lih=geometry(basis,"2\nLiH\nLi 0 0 0\nH 0 0 3\n");
    const auto water=geometry(basis,"3\nwater\nO .1 0 0\nH 1.4 1.1 .2\nH -1.6 1.0 0\n");
    require(std::abs(Tests{}.Test(basis)+74.9659011)<1.e-6, "Water STO-3G reference energy changed.");
    inputChecks(basis,h2);
    checkMolecularReferences(basis);
    checkOpenShellContinuity(basis,sto.parent_path());
    checkStabilityRestarts(basis,sto.parent_path());
    checkHydrogen(h2);
    checkCartesian(lih);
    checkCartesian(water);
    checkCorrelated(h2,lih);
    correlatedDipoles(basis);
    triplesDipole(lih);
    scalarSurface(h2);
    checkRollback(h2);
    checkPreconditioner(basis,sto.parent_path());
    for (double r : {1.,1.9}) {
        h2.molecule.atoms[1].SetPosition({0,0,r});
        compareMinima(h2);
    }
    compareMinima(water);
    relaxation(lih);
    std::cout<<"Surface, numerical derivatives, response, state matching and BFGS tests passed\n";
}

void runLargeBasisTests(const std::filesystem::path& sto)
{
    // Tilt the molecule so symmetry zeros do not mask errors in the Cartesian
    // f components or in the order of the four indices of the ERIs.
    Chemistry::Basis basis;
    basis.Load((sto.parent_path()/"aug-cc-pvtz.1.nw").string());
    auto mol=geometry(basis,"2\nCO\nC 0 0 0\nO .6 .8 1.9\n").molecule;
    struct Probe : RestrictedHartreeFock {
        void checkFock(const Eigen::MatrixXd& d) {
            Eigen::MatrixXd fast, direct;
            integralsRepository.SetUseLotsOfMemory(true);
            BuildSCFFock(1,d,fast);
            integralsRepository.SetUseLotsOfMemory(false);
            BuildSCFFock(1,d,direct);
            integralsRepository.SetUseLotsOfMemory(true);
            require((fast-direct).norm()<1.e-10,"Incorrect packed RHF contraction.");
        }
    } hf;
    hf.UseDIIS=true;
    hf.normalIterAfterDIIS=0;
    hf.Init(&mol);
    auto& eri=hf.integralsRepository;
    std::vector<const Orbitals::ContractedGaussianOrbital*> ao;
    for (const auto& atom:mol.atoms)
        for (const auto& shell:atom.shells)
            for (const auto& orbital:shell.basisFunctions) ao.push_back(&orbital);
    const int n=int(ao.size());
    require(n==110,"Unexpected Cartesian aug-cc-pVTZ dimension.");
    // Independent Hermite evaluation of tight-core / diffuse products.
    // The transfer recurrence loses precision if it transfers three powers
    // from a very tight product onto a diffuse one.
    auto diffuseZ=[&](unsigned order) {
        int best=-1;
        for (int i=0;i<n/2;++i) {
            const auto& q=ao[i]->angularMomentum;
            if (q.l || q.m || q.n!=order) continue;
            if (best<0 || ao[i]->gaussianOrbitals.front().alpha<ao[best]->gaussianOrbitals.front().alpha)
                best=i;
        }
        require(best>=0,"Missing diffuse Cartesian orbital.");
        return best;
    };
    const int f=diffuseZ(3), dzz=diffuseZ(2), p=diffuseZ(1), s=diffuseZ(0);
    Deriv::BasisDerivatives hermite(mol);
    for (const int k:{s,p}) {
        const double ref=hermite.eri(f,n/2,dzz,k,false).value;
        require(std::abs(eri.getElectronElectron(f,n/2,dzz,k)-ref)<1.e-12,
            "Loss of precision in tight-diffuse electron transfer.");
    }
    auto check=[&](int i,int j,int k,int l) {
        const double scalar=eri.getElectronElectron(ao[i],ao[j],ao[k],ao[l]);
        require(std::abs(eri.getElectronElectron(i,j,k,l)-scalar)<2.e-12,
            "Shell-wise and scalar electron repulsion integrals differ.");
        require(std::abs(scalar-hermite.eri(i,j,k,l,false).value)<2.e-11,
            "Cartesian integral disagrees with independent Hermite evaluation.");
        eri.ClearElectronElectronIntermediaries();
    };
    std::mt19937 rng(1729);
    for (int i=0;i<n;++i) {
        check(i,i,i,i);
        for (int t=0;t<6;++t) {
            const int j=rng()%n, k=rng()%n, l=rng()%n;
            check(i,j,k,l);
        }
    }
    Eigen::MatrixXd d=Eigen::MatrixXd::Identity(n,n);
    hf.checkFock(d);
    for (int i=0;i<n;++i)
        for (int j=0;j<=i;++j) d(i,j)=d(j,i)=std::sin(7*i+11*j)*.03;
    hf.checkFock(d);
    d(0,n-1)+=.5;
    hf.checkFock(d);
    const double energy=hf.CalculateStable();
    require(hf.converged,"Large-basis CO did not converge.");
    const double selective=hf.CalculateMp2Energy();
    const double full=hf.VisitMp2Amplitudes({});
    require(full<-.1 && std::abs(selective-full)<1.e-10,
        "Occupied-virtual and full MP2 transforms disagree.");
    mol.atoms.back().SetPosition({0.,0.,std::sqrt(4.61)});
    mol.Init();
    hf.Init(&mol);
    const double axial=hf.CalculateStable();
    require(hf.converged && std::abs(energy-axial)<1.e-9 && std::abs(hf.CalculateMp2Energy()-full)<1.e-9,
        "Rotating a large Cartesian basis changed its RHF or MP2 energy.");
    std::cout<<"Cartesian shell integrals, packed RHF and selective MP2 passed\n";
}
