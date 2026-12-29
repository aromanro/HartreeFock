#include "CIDetail.h"
#include "CIDirect.h"
#include "CISolverTests.h"
#include "ElectronicSolverPolicyTests.h"
#include "CIDirectTests.h"
#include "CASSCFTests.h"
#include "CIBenchmark.h"
#include "CISelectiveTests.h"
#include "PostHF.h"
#include "Constants.h"
#include "Basis.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include "SpinProjectedTransitionTests.h"

#include <Eigen/Cholesky>
#include <algorithm>
#include <filesystem>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <limits>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    using Eigen::MatrixXd;
    using Eigen::VectorXd;

    void requireCI(bool ok, const char* message)
    {
        if (!ok) throw std::runtime_error(message);
    }

    template<class Exception, class Action>
    void rejectCI(Action action)
    {
        try { action(); }
        catch (const Exception&) { return; }
        throw std::runtime_error("CI accepted an invalid request");
    }

    Systems::Molecule moleculeCI(const Chemistry::Basis& basis,
        std::initializer_list<std::pair<int,Vector3D<double>>> atoms, int na, int nb)
    {
        Systems::Molecule mol;
        for (const auto& entry : atoms) {
            const auto* atom=basis.FindAtomByZ(entry.first);
            if (!atom) throw std::runtime_error("Missing CI test basis");
            mol.atoms.push_back(*atom);
            mol.atoms.back().SetPosition(entry.second);
        }
        mol.alphaElectrons=na;
        mol.betaElectrons=nb;
        mol.Init();
        return mol;
    }

    Systems::Molecule fourHydrogens(const Chemistry::Basis& basis)
    {
        return moleculeCI(basis,{{1,{0.,0.,0.}},{1,{1.6,.2,-.3}},
            {1,{-.4,2.,.7}},{1,{.6,.4,1.8}}},2,2);
    }

    void checkCIInputs(const Chemistry::Basis& basis)
    {
        requireCI(CIDimension(75,1,1)==5625 && CIDimension(109,2,1)==641574 &&
            CIDimension(7,5,5)==441 && CIDimension(12,6,6)==853776, "Wrong CI dimensions");
        rejectCI<std::length_error>([]{ CIDimension(100,50,50); });
        rejectCI<std::length_error>([]{ CIDimension(50,25,25); });
        rejectCI<std::invalid_argument>([]{ CIDimension(2,3,1); });
        rejectCI<std::invalid_argument>([]{ ValidateActiveSpace({{0},{1,1},{3},1,1},4,2,2); });
        rejectCI<std::invalid_argument>([]{ ValidateActiveSpace({{0},{1,2},{3},1,0},4,2,2); });

        using SpinProjectionReference::State;
        for (int i=0; i<256; ++i) {
            std::vector<int> occ;
            for (int p=0; p<8; ++p) if (i & (1<<p)) occ.push_back(p);
            for (int p=0; p<8; ++p)
                for (bool create : {false,true}) {
                    auto next=occ;
                    int sign=CI::act(next,p,create);
                    int mask=0;
                    for (int slot : next) mask|=1<<slot;
                    auto expected=SpinProjectionReference::act(State::Unit(256,i),p,create);
                    requireCI((expected-sign*State::Unit(256,mask)).norm()==0., "CI ladder phase");
                }
        }
        auto mol=fourHydrogens(basis);
        RestrictedHartreeFock hf;
        hf.Init(&mol);
        const MatrixXd C=hf.GetOverlapMatrix().matrix.llt().matrixU().solve(MatrixXd::Identity(4,4));
        auto s=CI::allActive(4,2,2);
        rejectCI<std::length_error>([&]{CI::transform(hf,C,s,10);});
        auto in=CI::transform(hf,C,s,100000);
        const auto ao=hf.integralsRepository.GetSpatialIntegrals();
        for (int p=0;p<4;++p) for (int q=0;q<4;++q)
            for (int r=0;r<4;++r) for (int t=0;t<4;++t) {
                double v=0.;
                for (int i=0;i<4;++i) for (int j=0;j<4;++j)
                    for (int k=0;k<4;++k) for (int l=0;l<4;++l)
                        v+=C(i,p)*C(j,q)*C(k,r)*C(l,t)*ao(i,j,k,l);
                requireCI(std::abs(v-in.eri(4*p+q,4*r+t))<1.e-12,"CI ERI ordering");
            }
        std::cout << "CI-0 counts, overflow, phases and H4 AO transform passed\n";
    }

    void runHF(HartreeFockAlgorithm& hf,Systems::Molecule& mol)
    {
        hf.normalIterAfterDIIS=0;
        hf.Init(&mol);
        hf.Calculate();
        requireCI(hf.converged,"CI test HF reference did not converge");
    }

    Systems::Molecule waterCI(const Chemistry::Basis& basis)
    {
        return moleculeCI(basis,{{8,{0.,-.143225816552,0.}},
            {1,{1.638036840407,1.136548822547,0.}},{1,{-1.638036840407,1.136548822547,0.}}},5,5);
    }

    void checkStretchedN2(const Chemistry::Basis& basis, double r)
    {
        auto n2=moleculeCI(basis,{{7,{}},{7,{0.,0.,r}}},7,7);
        RestrictedHartreeFock hf;
        hf.alpha=.3;
        hf.initGuess=1.75;
        hf.normalIterAfterDIIS=0;
        hf.Init(&n2);
        hf.CalculateStable();
        requireCI(hf.converged,"Stretched N2 stable RHF reference");

        CIRequest req;
        req.space={{0,1,2,3},{4,5,6,7,8,9},{10,11,12,13,14,15,16,17},3,3};
        req.stateCount=3;
        req.twiceSpin=0;
        const auto ci=CalculateCASCI(hf,req);
        const CI::Space space(req.space,nullptr);
        requireCI(ci.totalHartree.size()==3 &&
            std::is_sorted(ci.totalHartree.data(),ci.totalHartree.data()+3) &&
            CI::spinAction(space,ci.coefficients).colwise().norm().maxCoeff()<1.e-7,
            "Stretched N2 CAS(6,6) singlets");
        // Check the reported absolute energies against independent, unshifted
        // products with the full integral transform and direct CI operator.
        const auto in=CI::transform(hf,hf.C,req.space,CIWorkspaceLimit(req));
        const CI::Direct op(in,space);
        for (int j=0;j<req.stateCount;++j) {
            const auto x=ci.coefficients.col(j);
            requireCI((op.apply(x)-ci.totalHartree[j]*x).norm()<=req.residualTolerance,
                "Stretched N2 CAS(6,6) Hamiltonian residual");
        }
    }

    void checkSplitValenceCI(const std::filesystem::path& directory)
    {
        // Put a singlet and triplet on opposite sides of the first root's
        // spin-resolution window. Their splitting is twice the exchange.
        CIIntegrals model;
        model.core=-100.;
        model.h=MatrixXd::Zero(2,2);
        model.h(1,1)=64.*std::numeric_limits<double>::epsilon()*100./1.e-7;
        model.eri=MatrixXd::Zero(4,4);
        model.eri.block<2,2>(1,1).setConstant(5.e-11);
        CIRequest all;
        all.space=CI::allActive(2,1,1);
        all.stateCount=0;
        const auto pair=SolveCI(model,all);
        requireCI(pair.totalHartree.size()==4 && std::abs(pair.spinSquared[1]-2.)<1.e-8 &&
            std::abs(pair.spinSquared[2])<1.e-8 &&
            std::abs(pair.totalHartree[2]-pair.totalHartree[1]-1.e-10)<1.e-12,
            "Spin resolution split an adjacent singlet/triplet pair");

        Chemistry::Basis basis;
        basis.Load((directory/"6-31g.1.nw").string());
        RestrictedHartreeFock hf;
        hf.alpha=.3;
        hf.initGuess=1.75;
        CIRequest req;
        req.twiceSpin=0;
        auto water=moleculeCI(basis,{{8,{}},{1,{0.,1.43,1.108}},{1,{0.,-1.43,1.108}}},5,5);
        runHF(hf,water);
        req.space={{0,1,2},{3,4,5,6},{7,8,9,10,11,12},2,2};
        const auto optimized=CalculateCASSCF(hf,req);
        requireCI(optimized.gradientNorm<1.e-6 &&
            std::abs(optimized.objective+76.0370001445)<1.e-7,
            "Water 6-31G CAS(4,4) orbital optimization");

        // The large inactive energy hides small singlet-triplet splittings.
        // Both eigenpair residuals and spin purity must survive dissociation.
        req.space={{0,1,2,3,4,5},{6,7},{8,9,10,11,12,13,14,15,16,17},1,1};
        req.stateCount=3;
        for (double r : {9.,12.}) {
            auto n2=moleculeCI(basis,{{7,{}},{7,{0.,0.,r}}},7,7);
            runHF(hf,n2);
            const auto ci=CalculateCASCI(hf,req);
            const CI::Space space(req.space,nullptr);
            requireCI(ci.totalHartree.size()==3 && ci.residualNorm.maxCoeff()<=req.residualTolerance &&
                CI::spinAction(space,ci.coefficients).norm()<1.e-7 &&
                std::is_sorted(ci.totalHartree.data(),ci.totalHartree.data()+3),
                "Stretched N2 6-31G CASCI singlets");
        }
        for (double r : {8.5,11.}) checkStretchedN2(basis,r);
        Chemistry::Basis smaller;
        smaller.Load((directory/"3-21g.1.nw").string());
        checkStretchedN2(smaller,8.);
        // Carry the accepted density along the scan, including through the
        // change of RHF solution on the way to the stretched C2 point.
        auto carbon=moleculeCI(basis,{{6,{}},{6,{1.,0.,0.}}},6,6);
        RestrictedHartreeFock scan;
        scan.alpha=.3;
        scan.initGuess=1.75;
        scan.normalIterAfterDIIS=0;
        scan.reuseDensity=true;
        for (double r : {.7,.85,1.,1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.85,2.,2.2,2.5}) {
            carbon.atoms[0].SetPosition({-r/(2.*Bohr),0.,0.});
            carbon.atoms[1].SetPosition({r/(2.*Bohr),0.,0.});
            carbon.Init();
            scan.Init(&carbon);
            scan.CalculateStable();
            requireCI(scan.converged,"C2 6-31G warm scan reference");
        }
        CISettings ci;
        ci.twiceSpin=0;
        ci.inactive={0,1,2,3};
        ci.active={4,5,6,7};
        const double total=PostHFScanEnergy(scan,PostHFMethod::CASCI,1,ci,CIScanQuantity::GroundTotal);
        requireCI(std::abs(total+75.20291614945)<1.e-7,"Stretched C2 6-31G CASCI energy");
        std::cout << "Split-valence water CASSCF and stretched N2 and C2 CASCI passed\n";
    }

    // Literal second quantization on all 256 Fock slots, without the production links.
    void checkH4Matrix(const CIIntegrals& in)
    {
        using namespace SpinProjectionReference;
        const CI::Space space(CI::allActive(4,2,2),nullptr);
        const MatrixXd h=CI::dense(in,space);
        for (int d=0;d<36;++d) {
            unsigned mask=0;
            for (int p : space.determinant(d)) mask|=1u<<p;
            State ket=State::Unit(256,mask), out=in.core*ket;
            for (int q=0;q<8;++q) if (mask & (1u<<q)) {
                const auto one=act(ket,q,false);
                for (int p=q/4*4;p<q/4*4+4;++p) {
                    out+=in.h(p%4,q%4)*act(one,p,true);
                    for (int s=0;s<8;++s) if (s!=q && (mask & (1u<<s))) {
                        const auto two=act(one,s,false);
                        for (int r=s/4*4;r<s/4*4+4;++r)
                            out+=.5*in.eri(p%4*4+q%4,r%4*4+s%4)*act(act(two,r,true),p,true);
                    }
                }
            }
            for (int e=0;e<36;++e) {
                unsigned other=0;
                for (int p : space.determinant(e)) other|=1u<<p;
                requireCI(std::abs(out[other]-h(e,d))<1.e-11,"H4 literal CI Hamiltonian");
            }
        }
    }

    void checkDenseCI(const Chemistry::Basis& basis)
    {
        auto mol=moleculeCI(basis,{{1,{}},{1,{0.,0.,1.4}}},1,1);
        RestrictedHartreeFock hf;
        runHF(hf,mol);
        CIRequest req;
        req.stateCount=0;
        const auto h2=CalculateFCI(hf,req);
        const Eigen::Vector4d expected(-1.137275943617,-.531807570497,-.169291740911,.481138080772);
        requireCI(h2.totalHartree.isApprox(expected,1.e-9),"H2 FCI vs PySCF");
        const auto in=CI::transform(hf,hf.C,h2.space,100000);
        const MatrixXd h=CI::dense(in,CI::Space(h2.space,nullptr));
        requireCI(std::abs(h(0,0)-hf.GetTotalEnergy())<1.e-9 &&
            std::abs(h(3,0)-h(1,2))<1.e-10 && h(3,0)>0. &&
            std::abs(h(0,1))+std::abs(h(0,2))+std::abs(h(1,3))+std::abs(h(2,3))<1.e-10,
            "H2 Slater-Condon matrix");
        auto h4=fourHydrogens(basis);
        runHF(hf,h4);
        auto states=CalculateFCI(hf,req);
        checkH4Matrix(CI::transform(hf,hf.C,states.space,100000));
        requireCI(std::abs(states.totalHartree[0]+1.908408904960)<1.e-9,"H4 FCI vs PySCF");
        auto water=waterCI(basis);
        runHF(hf,water);
        req.stateCount=4;
        const auto w=CalculateFCI(hf,req);
        std::cout << "CI-1 water " << w.totalHartree.transpose() << '\n';
        requireCI(w.coefficients.rows()==441 && w.totalHartree.isApprox(Eigen::Vector4d(
            -75.012980198443,-74.736462542171,-74.688674232298,-74.653187715084),1.e-9),
            "Water FCI vs PySCF");
        requireCI(CIStrings(75,1).back()[0]==74 && CIStrings(4,2)[3]==std::vector<int>({0,3}),
            "CI combinatorial ordering");
        std::cout << "CI-1 H2, H4 and water FCI passed\n";
    }

    void checkCIProperties(const Chemistry::Basis& basis,const std::filesystem::path& dir)
    {
        auto mol=moleculeCI(basis,{{1,{}},{1,{0.,0.,1.4}}},1,1);
        RestrictedHartreeFock hf;
        runHF(hf,mol);
        CIRequest req;
        req.stateCount=0;
        req.wantTransitionMoments=true;
        const auto all=CalculateFCI(hf,req);
        requireCI(all.spinSquared.isApprox(Eigen::Vector4d(0.,2.,0.,0.),1.e-10) &&
            all.spectrum.transitions.size()==3 &&
            all.spectrum.transitions[0].getOscillatorStrength()<1.e-14 &&
            std::abs(all.naturalOccupations(0,0)-1.974590409815)<1.e-9,"H2 spin and occupations");
        req.twiceSpin=0;
        auto singlets=CalculateFCI(hf,req);
        const auto& lines=singlets.spectrum.transitions;
        requireCI(lines.size()==2 && std::abs(lines[0].getOscillatorStrength()-.868139037965)<1.e-9 &&
            lines[1].getOscillatorStrength()<1.e-12,"H2 singlet strengths vs PySCF");
        const auto mu=lines[0].transitionDipole;
        singlets.coefficients.col(1)*=-1.;
        hf.GetMomentMatrix().matrixZ+=10.*hf.GetOverlapMatrix().matrix;
        requireCI((CITransition(hf,singlets,0,1).transitionDipole+mu).Length()<1.e-10,
            "CI transition phase or origin");
        auto triplet=all.space;
        triplet.nAlpha=2;
        triplet.nBeta=0;
        req.space=triplet;
        req.twiceSpin=2;
        const auto in=CI::transform(hf,hf.C,all.space,100000);
        requireCI(std::abs(SolveCI(in,req).totalHartree[0]-all.totalHartree[1])<1.e-10,
            "H2 triplet Ms equivalence");
        req.space=all.space;
        CIIntegrals zero{0.,MatrixXd::Zero(2,2),MatrixXd::Zero(4,4)};
        requireCI(SolveCI(zero,req).totalHartree.size()==1,"Degenerate spin resolution");
        req.twiceSpin=1;
        rejectCI<std::invalid_argument>([&]{SolveCI(in,req);});
        auto li=moleculeCI(basis,{{3,{}}},2,1);
        UnrestrictedHartreeFock uhf;
        uhf.addAsymmetry=false;
        runHF(uhf,li);
        req.stateCount=4;
        const auto doublets=CalculateFCI(uhf,req);
        double f=0.;
        for (const auto& line : doublets.spectrum.transitions) f+=line.getOscillatorStrength();
        requireCI(std::abs(doublets.totalHartree[0]+7.315836552851)<1.e-9 &&
            std::abs(f-3.*.186778516349)<1.e-8,"Li FCI multiplet vs PySCF");
        Chemistry::Basis diffuse;
        diffuse.Load((dir/"d-aug-cc-pvtz.0.nw").string());
        auto atom=moleculeCI(diffuse,{{1,{}}},1,0);
        runHF(uhf,atom);
        req.stateCount=0;
        auto hydrogen=CalculateFCI(uhf,req);
        double e=0.;
        f=0.;
        for (const auto& line : hydrogen.spectrum.transitions) {
            if (line.getOscillatorStrength()<1.e-10) continue;
            if (e==0.) e=line.getEnergyEV();
            if (std::abs(line.getEnergyEV()-e)<1.e-6) f+=line.getOscillatorStrength();
        }
        requireCI(std::abs(e-10.21046155)<1.e-6 && std::abs(f-.41552381)<1.e-7,
            "Hydrogen bright P manifold");
        std::cout << "CI-2 spins, occupations, H, Li and H2 oscillator strengths passed\n";
    }

    void checkFixedCAS(const Chemistry::Basis& basis)
    {
        auto liH=moleculeCI(basis,{{3,{}},{1,{0.,0.,3.}}},2,2);
        RestrictedHartreeFock hf;
        hf.alpha=.3;
        hf.initGuess=1.75;
        runHF(hf,liH);
        const MatrixXd c=hf.C;
        CIRequest req;
        req.space={{0},{1,2},{3,4,5},1,1};
        req.stateCount=0;
        req.wantTransitionMoments=true;
        const auto cas=CalculateCASCI(hf,req);
        std::cout << "CI-3 LiH CASCI " << cas.totalHartree.transpose() << '\n';
        requireCI(cas.totalHartree.isApprox(Eigen::Vector4d(-7.862504477546,-7.721558290512,
            -7.707343866755,-7.164813998727),1.e-8) &&
            std::abs(cas.spectrum.transitions.at(1).getOscillatorStrength()-.043188420511)<1.e-7,
            "LiH CAS(2,2) vs PySCF");
        const auto full=CI::allActive(6,2,2);
        const MatrixXd f=CI::dense(CI::transform(hf,c,full,100000),CI::Space(full,nullptr));
        const MatrixXd h=CI::dense(CI::transform(hf,c,req.space,100000),CI::Space(req.space,nullptr));
        // Ranks (0,1) and (0,2) are 0 and 1 of 15 per spin.
        for (int i=0;i<4;++i) for (int j=0;j<4;++j)
            requireCI(std::abs(h(i,j)-f(i%2+15*(i/2),j%2+15*(j/2)))<1.e-11,"LiH restricted FCI submatrix");
        MatrixXd rotated=c;
        rotated.col(1)=.8*c.col(1)+.6*c.col(2);
        rotated.col(2)=.6*c.col(1)-.8*c.col(2);
        std::swap(req.space.active[0],req.space.active[1]);
        const auto other=CalculateCASCI(hf,req,rotated);
        requireCI(other.totalHartree.isApprox(cas.totalHartree,1.e-12) && c==hf.C,
            "CASCI intrablock invariance or reference mutation");
        req.space=full;
        req.stateCount=4;
        const auto all=CalculateCASCI(hf,req,rotated);
        const auto fci=CalculateFCI(hf,req);
        requireCI(all.totalHartree.isApprox(fci.totalHartree,1.e-11) &&
            std::abs(all.totalHartree[0]+7.882504329372)<1.e-9, "LiH all-active CASCI vs FCI or PySCF");
        req.workspaceBytes=1;
        rejectCI<std::length_error>([&]{CalculateFCI(hf,req);});
        hf.terminate=true;
        rejectCI<std::runtime_error>([&]{CalculateCASCI(hf,req);});
        std::cout << "CI-3 inactive core, rotation, FCI limit and cancellation passed\n";
    }

    void checkDirectCI(const Chemistry::Basis& basis)
    {
        checkCISolver();
        checkElectronicSolverPolicy();
        checkCIDirect();
        RestrictedHartreeFock hf;
        auto water=waterCI(basis);
        runHF(hf,water);
        CIRequest req;
        req.stateCount=4;
        req.wantTransitionMoments=true;
        req.algorithm=CIAlgorithm::Davidson;
        req.maxSubspace=15;
        const auto w=CalculateFCI(hf,req);
        requireCI(w.restarts>0 && w.products>0 && w.residualNorm.maxCoeff()<1.e-9 &&
            (w.totalHartree-Eigen::Vector4d(-75.012980198443,-74.736462542171,
                -74.688674232298,-74.653187715084)).norm()<1.e-9 &&
            std::abs(w.spectrum.transitions.at(1).getOscillatorStrength()-.001852686070)<1.e-8,
            "Direct water FCI vs PySCF");
        req.algorithm=CIAlgorithm::Automatic;
        req.workspaceBytes=1u<<20;
        req.twiceSpin=0;
        req.stateCount=2;
        req.maxSubspace=0;
        const auto filtered=CalculateFCI(hf,req);
        requireCI(filtered.workspaceEstimate<=req.workspaceBytes && filtered.products>0 &&
            std::abs(filtered.totalHartree[1]-w.totalHartree[2])<1.e-10 &&
            filtered.spinSquared.norm()<1.e-8, "Davidson spin selection or budget");
        req.algorithm=CIAlgorithm::Dense;
        rejectCI<std::length_error>([&]{CalculateFCI(hf,req);});
        req.algorithm=CIAlgorithm::Davidson;
        req.maxIterations=1;
        rejectCI<std::runtime_error>([&]{CalculateFCI(hf,req);});
        req.maxIterations=200;
        req.workspaceBytes=50000;
        rejectCI<std::length_error>([&]{CalculateFCI(hf,req);});
        // All four states are degenerate. The first truncated cluster must
        // grow before resolving the singlet and triplet subspaces.
        req.space=CI::allActive(2,1,1);
        req.stateCount=1;
        req.twiceSpin=2;
        CIIntegrals zero{0.,MatrixXd::Zero(2,2),MatrixXd::Zero(4,4)};
        const auto triplet=SolveCI(zero,req);
        requireCI(std::abs(triplet.spinSquared[0]-2.)<1.e-12,"Davidson boundary degeneracy");
        req.twiceSpin.reset();
        zero.eri(0,0)=zero.eri(3,3)=1.;
        zero.eri.block<2,2>(1,1).setConstant(2.e-10);
        const auto first=SolveCI(zero,req);
        requireCI(std::abs(first.spinSquared[0]-2.)<1.e-10 &&
            std::abs(first.totalHartree[0]+2.e-10)<1.e-13,"CI energy order after spin resolution");
        req.stateCount=0;
        zero.eri.setZero();
        zero.eri.block<2,2>(1,1).setConstant(1.e-11);
        zero.h << 0.,4.e-11,4.e-11,1.3e-10;
        const auto close=SolveCI(zero,req);
        requireCI(close.residualNorm.maxCoeff()<1.e-15 &&
            std::is_sorted(close.totalHartree.data(),close.totalHartree.data()+4),
            "Near-degenerate singlets lost their individual energies");
        std::cout << "CI-5 direct products, Davidson and filtered water passed ("
            << w.products << " products, " << w.restarts << " restarts)\n";
    }

    void checkDensityContractions(const Chemistry::Basis& basis)
    {
        auto mol=fourHydrogens(basis);
        RestrictedHartreeFock hf;
        runHF(hf,mol);
        CIRequest req;
        req.stateCount=3;
        const auto ci=CalculateFCI(hf,req);
        const auto in=CI::transform(hf,hf.C,ci.space,100000);
        for (int j : {0,2}) {
            const auto dm=ComputeCIDensity(ci,0,j,true);
            const auto reverse=ComputeCIDensity(ci,j,0,true);
            const double energy=(dm.one.array()*in.h.array()).sum()+
                .5*(dm.pair.array()*in.eri.array()).sum();
            requireCI(std::abs(energy-(j?0.:ci.totalHartree[0]-in.core))<1.e-10 &&
                std::abs(dm.one.trace()-(j?0.:4.))<1.e-10 &&
                (dm.one-reverse.one.transpose()).norm()<1.e-10,"H4 density energy or trace");
            for (int p=0;p<4;++p) for (int q=0;q<4;++q) {
                double x=0.;
                for (int r=0;r<4;++r) {
                    x+=dm.pair(4*p+q,4*r+r);
                    for (int t=0;t<4;++t)
                        requireCI(std::abs(dm.pair(4*p+q,4*r+t)-reverse.pair(4*q+p,4*t+r))<1.e-10,
                            "H4 conjugate transition 2-RDM");
                }
                requireCI(std::abs(x-3.*dm.one(p,q))<1.e-10,"H4 2-RDM contraction");
            }
        }
        CIResult huge;
        huge.space=CI::allActive(500,2,0);
        huge.coefficients=VectorXd::Zero(124750);
        rejectCI<std::length_error>([&]{ComputeCIDensity(huge,0,0);});
    }

    void checkSelectiveSolver(const Chemistry::Basis& basis)
    {
        auto mol=CASSCFTests::LiH(basis);
        RestrictedHartreeFock hf;
        CASSCFTests::runHF(hf,mol);
        auto req=CASSCFTests::valence();
        req.wantTransitionMoments=true;
        req.stateCount=2;
        auto ref=req;
        ref.selective=false;
        auto compare=[](const CIResult& x, const CIResult& y) {
            requireCI((x.totalHartree-y.totalHartree).norm()<1.e-7 &&
                std::abs(x.spectrum.transitions.at(0).getOscillatorStrength()-
                    y.spectrum.transitions.at(0).getOscillatorStrength())<1.e-5,
                "Full vs selective CI solver");
        };
        compare(CalculateCASCI(hf,req),CalculateCASCI(hf,ref));
        checkSelectiveCASSCF(basis);
    }

    void checkSequence(const Chemistry::Basis& basis)
    {
        auto mol=CASSCFTests::LiH(basis);
        RestrictedHartreeFock hf;
        CASSCFTests::runHF(hf,mol);
        CISequence scan;
        CISettings ci;
        ci.inactive={0};
        ci.active={1,2};
        ci.weights={1.,1.};
        const auto start=CalculateFCI(hf);
        const auto a=scan.Calculate(hf,PostHFMethod::CASSCF,1,ci,CIScanQuantity::ExcitedTotal);
        hf.terminate=true;
        rejectCI<std::runtime_error>([&]{scan.Calculate(hf,PostHFMethod::CASSCF,1,ci,CIScanQuantity::Gap);});
        hf.terminate=false;
        mol=CASSCFTests::LiH(basis,3.1);
        CASSCFTests::runHF(hf,mol);
        rejectCI<std::invalid_argument>([&]{CITransition(hf,start,0,0);});
        const auto b=scan.Calculate(hf,PostHFMethod::CASSCF,1,ci,CIScanQuantity::Gap);
        const auto& pts=scan.Points();
        requireCI(pts.size()==2 && std::abs(a+7.725588466719)<3.e-7 &&
            std::abs(b-(7.853203247505-7.726957978916))<3.e-7 &&
            pts[1].stateOverlap>.99 && pts[1].upperIndex==1 &&
            pts[1].dipole[2]*pts[0].dipole[2]>0. &&
            std::abs((2./3.)*b*std::pow(pts[1].dipole[2],2)-.084799058316)<1.e-5,
            "Tracked LiH SA-CASSCF bond scan");
    }
}

void runCITests(const std::filesystem::path& sto, bool benchmark, bool fullDense)
{
    Chemistry::Basis basis;
    basis.Load(sto.string());
    if (benchmark) return runCIBenchmark(basis,fullDense);
    std::cout << std::setprecision(13);
    checkCIInputs(basis);
    checkDenseCI(basis);
    checkSplitValenceCI(sto.parent_path());
    checkCIProperties(basis,sto.parent_path());
    checkFixedCAS(basis);
    checkDirectCI(basis);
    checkCIGradients(basis);
    checkDensityContractions(basis);
    std::cout << "CI-6 densities and orbital gradients passed\n";
    checkCASSCF(basis);
    std::cout << "CI-7 ground-state CASSCF passed\n";
    checkStateAveraging(basis);
    checkSequence(basis);
    std::cout << "CI-8 state averaging and tracking passed\n";
    checkCISelective(basis);
    checkSelectiveSolver(basis);
    std::cout << "CI-9 selective CASCI and CASSCF vs full transforms passed\n";
}
