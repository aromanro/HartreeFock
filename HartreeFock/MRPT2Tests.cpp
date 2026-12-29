#include "MRPT2Detail.h"
#include "MRPT2Contract.h"
#include "MRPT2SolverTests.h"
#include "MRPT2AdaptersTests.h"
#include "MRPT2Space.h"
#include "CASSCFTests.h"
#include "MRPT2IntegralTests.h"
#include <filesystem>
#include <iomanip>
#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <psapi.h>
#endif

namespace {
    using namespace HartreeFock;
    using namespace CASSCFTests;
    template<class Error=std::invalid_argument,class F> void reject(F f) {
        try { f(); } catch (const Error&) { return; }
        throw std::runtime_error("Invalid MRPT2 request accepted");
    }
    void testParent(const Chemistry::Basis& basis) {
        auto mol=LiH(basis);
        RestrictedHartreeFock hf;
        runHF(hf,mol);
        auto req=valence();
        req.stateCount=2;
        const auto p=CalculateCASCI(hf,req);
        auto q=p;
        MRPT2Options opts;
        opts.parentColumns={1,0};
        auto validate=[&]{PT::validate(hf,q,ParentMethod::CASCI,{},opts);};
        validate();
        const CI::Space space(p.space,nullptr);
        const auto in=CI::transform(hf,p.orbitalsAO,p.space,CIWorkspaceLimit(req));
        auto root=[&]{PT::validateRoot(q,0,space,in);};
        root();
        PT::validateRoot(q,1,space,in);
        q.spinSquared[0]=2.; reject(root);
        q=p; q.totalHartree[0]+=.01; reject(root);
        q=p; q.coefficients.col(1)=q.coefficients.col(0); reject(validate);
        q=p; q.spectrum.reference.geometry[0].positionBohr.Z=.001; reject(validate);
        q=p; q.orbitalsAO(0,0)+=.1; reject(validate);
        q=p; q.residualNorm[0]=.1; reject(validate);
        const double h00=hf.h(0,0);
        q=p; hf.h(0,0)+=.01; reject(validate); hf.h(0,0)=h00;
        opts.frozenInactive={0,0}; reject(validate);
        opts.frozenInactive={2}; reject(validate);
        opts.frozenInactive={0}; validate();
        opts.parentColumns={1,1}; reject(validate);
        opts.parentColumns={2}; reject(validate);
        opts={}; opts.ipeaHartree=.25; reject(validate);
        opts={}; opts.metricRelative=-1.; reject(validate);
        opts={}; opts.shift=ShiftKind::Real; opts.shiftHartree=.2; reject(validate);
        opts={}; hf.terminate=true; reject<std::runtime_error>(validate); hf.terminate=false;
        validate();
        std::cout<<"PT-0 LiH CASCI parent "<<p.totalHartree[0]<<" and validation passed\n";
    }

    void testProjection(const Chemistry::Basis& basis) {
        auto mol=LiH(basis);
        RestrictedHartreeFock hf;
        runHF(hf,mol);
        const auto p=CalculateCASCI(hf,valence());
        const auto a=PT::integrals(hf,p,ComputeCIDensity(p,0,0).one,{},false,CIWorkspaceLimit({}));
        const CI::Space parent(p.space,nullptr);
        const auto ref=PT::reference(a,parent,p.coefficients.col(0),p.totalHartree[0],
            mol.NuclearRepulsionEnergy(),true);
        std::size_t rows=0;
        double norm=0.;
        std::vector<bool> used(ref.source.size());
        PT::patterns(a,[&](const PT::Pattern& key) {
            for (const auto& spin : PT::sectors(key,a,p.space)) {
                const CI::Space space(CI::allActive(a.k,spin.na,spin.nb),nullptr);
                for (Eigen::Index i=0;i<space.dim;++i) {
                    const auto full=PT::embed(a,space.determinant(i),spin);
                    const auto d=PT::rank(full,a.m,ref.alphaCount);
                    check(!used.at(d),"Duplicate PT2 row");
                    used[d]=true;
                }
                rows+=space.dim;
                norm+=PT::gather(ref,a,spin,space).squaredNorm();
            }
        });
        check(parent.dim==4 && rows==158 && ref.source.size()-rows-parent.dim==63 &&
            std::abs(norm-ref.variance)<1.e-12 && std::abs(a.f0+5.270195465804855)<2.e-7,
            "LiH full sector, variance or PySCF Fock expectation");
        std::cout<<"PT-2 LiH 4 + "<<rows<<" + 63 rows, source norm squared "<<norm<<"\n";
    }

    Systems::Molecule hydrogen(const Chemistry::Basis& basis,int n) {
        Systems::Molecule mol;
        const Vector3D<double> points[]={{0.,0.,0.},{1.6,.2,-.3},{-.4,2.,.7},{.6,.4,1.8}};
        for (int i=0;i<n;++i) {
            mol.atoms.push_back(*basis.FindAtomByZ(1));
            mol.atoms.back().SetPosition(n==4 ? points[i] : Vector3D<double>(0.,0.,i*(n==2 ? 1.4 : 1.8)));
        }
        mol.alphaElectrons=mol.betaElectrons=n/2;
        mol.Init();
        return mol;
    }
    struct Fixture {
        int atoms; // zero denotes LiH
        bool optimize;
        double parent,sc,cas;
        int raw,rank;
        std::vector<double> classes;
    };
    const Fixture targets[]={
        {2,false,-1.116714325063,-.010359155964,-.013157870053,4,2,{}},
        {0,false,-7.862504477546,-.010180474714,-.012727779980,220,57,
            {-.000000045764,-.000086749201,-.002227033057,-.000003257158,
             -.000001793140,-.007733669824,-.000077371964,-.000050554606}},
        {0,true,-7.881214343110,-.000749390695,-.001096968627,220,57,
            {0.,-.000019357949,0.,-.000005946947,-.000014796415,-.000531016703,
             -.000086866656,-.000091406026}},
        {4,true,-1.878322934750,-.015824114573,-.017863884477,70,15,{}},
        {6,false,-3.170228733082,-.055938566802,-.052658065242,252,72,
            {-.000689580115,-.003777374659,-.000568773468,-.031318203515,
             -.004637830761,-.002750648113,-.003592397318,-.008603758853}},
        {6,true,-3.176655781962,-.037865315354,-.043900239664,252,72,{}},
        {6,false,-3.205043792969,-.032072830358,-.029683641006,378,100,{}}
    };
    MRPT2State run(const HartreeFockAlgorithm& hf,const CIResult& p,MRPT2Options opts) {
        const auto origin=p.optimizedWeights.empty() ? ParentMethod::CASCI : ParentMethod::CASSCF;
        return CalculateMRPT2(hf,p,origin,p.optimizedWeights,opts).at(0);
    }
    void testCAS(const HartreeFockAlgorithm& hf,const CIResult& p,const Fixture& test) {
        MRPT2Options o;
        o.method=MRPT2Method::SingleStateCASPT2;
        for (auto shift : {ShiftKind::None,ShiftKind::Real,ShiftKind::SpectralImaginary}) {
            o.shift=shift;
            o.shiftHartree=shift==ShiftKind::None ? 0. : .1;
            o.backend=PTBackend::Reference;
            auto a=run(hf,p,o);
            if (shift==ShiftKind::None) {
                std::cout<<"CASPT2 rank "<<a.retainedRank<<"/"<<a.rawColumns<<" E2 "
                         <<a.correctionHartree<<" total "<<a.totalHartree<<" weight "<<a.referenceWeight<<"\n";
                check(std::abs(a.correctionHartree-test.cas)<1.e-7 &&
                    std::abs(a.totalHartree-test.parent-test.cas)<1.e-7 &&
                    std::abs(*a.projectedHartree-*a.hylleraasHartree)<1.e-10 &&
                    a.rawColumns==test.raw && a.retainedRank==test.rank &&
                    a.projectionError<1.e-10 && a.residual<1.e-10,"SS-CASPT2 vs independent Fock calculation");
                if (test.atoms==2)
                    check(run(hf,CalculateFCI(hf),o).correctionHartree==0.,"All-active CASPT2");
                if (test.atoms==6 && (test.optimize || test.rank==100))
                    check(std::abs(a.correctionHartree-(test.optimize ? -.0439002376 : -.0296836410))<1.e-7,
                        "H6 CASPT2 vs OpenMolcas");
                if (test.optimize && test.atoms!=6) {
                    check(std::abs(a.correctionHartree-(test.atoms ? -.0178638846 : -.0010969688))<1.e-7,
                        "Unshifted CASPT2 vs OpenMolcas");
                    if (!test.atoms)
                        check(std::abs(*a.closestDenominator-.4138474076)<2.e-6 &&
                            std::abs(a.firstOrderNormSquared-.0010769244)<1.e-7,"LiH CASPT2 diagnostics");
                    auto frozen=o;
                    frozen.frozenInactive={0};
                    const auto f=run(hf,p,frozen);
                    check(std::abs(f.correctionHartree-(test.atoms ? -.0005660422 : -.0008707498))<1.e-7,
                        "Frozen CASPT2 vs OpenMolcas");
                }
            }
            if (shift==ShiftKind::Real && test.optimize && test.atoms!=6) {
                check(std::abs(*a.projectedHartree-(test.atoms ? -.0169891121 : -.0010001034))<1.e-7 &&
                    std::abs(a.correctionHartree-(test.atoms ? -.0178187701 : -.0010872652))<1.e-7 &&
                    std::abs(*a.projectedHartree-.1*a.firstOrderNormSquared-a.correctionHartree)<1.e-10,
                    "Real-shift CASPT2 vs OpenMolcas");
            }
            o.backend=PTBackend::Streamed;
            const auto b=run(hf,p,o);
            if (shift==ShiftKind::None && test.atoms==6 && !test.optimize && test.rank==72)
                check(std::abs(a.correctionHartree+.0526580652)<1.e-10 &&
                      std::abs(b.correctionHartree+.0526580652)<1.e-10,
                      "H6 CIonly vs OpenMolcas with corrected A-E coupling");
            if (shift==ShiftKind::None && test.rank==57 && !test.optimize) {
                auto tight=o;
                tight.backend=PTBackend::Automatic;
                tight.workspaceBytes=b.peakEstimatedBytes;
                check(run(hf,p,tight).backend==PTBackend::Streamed,"Automatic CASPT2 memory fallback");
                --tight.workspaceBytes;
                reject<std::length_error>([&]{run(hf,p,tight);});
                for (double scale : {.1,10.}) {
                    auto varied=o;
                    varied.metricAbsolute*=scale;
                    varied.metricRelative*=scale;
                    const auto again=run(hf,p,varied);
                    check(again.retainedRank==b.retainedRank &&
                        std::abs(again.correctionHartree-b.correctionHartree)<1.e-10,"PT2 rank sensitivity");
                }
                auto cutoff=o;
                cutoff.metricRelative=1.;
                reject<std::runtime_error>([&]{run(hf,p,cutoff);});
            }
            double sum=0.;
            for (const auto& cls : b.classes) sum+=cls.correctionHartree;
            check(std::abs(sum-*b.projectedHartree)<1.e-10 &&
                std::abs(a.correctionHartree-b.correctionHartree)<1.e-10 &&
                std::abs(*a.projectedHartree-*b.projectedHartree)<1.e-9 &&
                std::abs(a.firstOrderNormSquared-b.firstOrderNormSquared)<1.e-9 &&
                b.iterations>0 && b.residual<1.e-9 && b.peakEstimatedBytes<a.peakEstimatedBytes,
                "Dense vs matrix-free CASPT2");
            if (shift==ShiftKind::None)
                std::cout<<"PT-9 full/stream workspace "<<a.peakEstimatedBytes<<"/"<<b.peakEstimatedBytes
                    <<" bytes, transform/source/solve seconds "<<a.transformSeconds<<"/"<<a.sourceSeconds
                    <<"/"<<a.solveSeconds<<" vs "<<b.transformSeconds<<"/"<<b.sourceSeconds<<"/"
                    <<b.solveSeconds<<", MINRES steps "<<b.iterations<<"\n";
        }
    }

    void testMolecules(const Chemistry::Basis& basis) {
        for (const auto& test : targets) {
            auto mol=test.atoms ? hydrogen(basis,test.atoms) : LiH(basis);
            RestrictedHartreeFock hf;
            hf.normalIterAfterDIIS=0;
            hf.Init(&mol);
            hf.Calculate();
            auto req=valence();
            if (test.atoms==2) req.space={{},{0},{1},1,1};
            if (test.atoms==4) req.space.external={3};
            if (test.atoms==6) req.space={{0,1},{2,3},{4,5},1,1};
            if (test.rank==100) req.space={{0},{1,2,3,4},{5},2,2};
            const auto p=test.optimize ? CalculateCASSCF(hf,req) : CalculateCASCI(hf,req);
            const auto saved=p.coefficients;
            MRPT2Options o;
            o.backend=PTBackend::Reference;
            const auto r=run(hf,p,o);
            std::cout<<"SC reference parent "<<r.parentHartree<<" correction "<<r.correctionHartree
                     <<" total "<<r.totalHartree<<"\n";
            check(std::abs(r.parentHartree-test.parent)<1.e-7 &&
                std::abs(r.correctionHartree-test.sc)<1.e-7 &&
                std::abs(r.totalHartree-test.parent-test.sc)<1.e-7 && r.referenceWeight>0. &&
                r.referenceWeight<1.,"SC-NEVPT2 vs PySCF");
            for (std::size_t i=0;i<test.classes.size();++i)
                check(std::abs(r.classes[i].correctionHartree-test.classes[i])<
                    (test.optimize ? 1.e-7 : 1.e-9),"SC class vs PySCF");
            if (test.optimize && !test.atoms) {
                reject([&]{CalculateMRPT2(hf,p,ParentMethod::CASSCF,{0.},o);});
                reject([&]{CalculateMRPT2(hf,p,ParentMethod::CASCI,{},o);});
                auto stale=p;
                stale.gradientNorm=stale.orbitalTolerance;
                reject([&]{run(hf,stale,o);});
            }
            if (test.atoms==2) {
                check(std::abs(*r.classes[5].closestDenominator-3.171535575896)<1.e-7,"Dyall vacuum");
                check(run(hf,CalculateFCI(hf),o).correctionHartree==0.,"All-active correction");
                const double mp2=hf.CalculateMp2Energy();
                const auto eri=hf.integralsRepository.TransformSpatialIntegrals(hf.C);
                const double pair=eri(1,0,1,0);
                const double gap=2.*(hf.eigenvals[1]-hf.eigenvals[0]);
                check(std::abs(mp2+pair*pair/gap)<1.e-10 &&
                    std::abs(mp2-test.cas)<1.e-8,"Zero-active algebraic limit vs RHF MP2");
            }
            o.backend=PTBackend::Streamed;
            const auto x=run(hf,p,o);
            for (int i=0;i<8;++i) {
                const auto& a=r.classes[i];
                const auto& b=x.classes[i];
                check(std::abs(a.correctionHartree-b.correctionHartree)<1.e-10 &&
                    std::abs(a.sourceNormSquared-b.sourceNormSquared)<1.e-10 &&
                    a.retainedPatterns==b.retainedPatterns,"SC reference vs streamed class");
            }
            check(std::abs(x.firstOrderNormSquared-r.firstOrderNormSquared)<1.e-10 &&
                x.peakEstimatedBytes<r.peakEstimatedBytes && saved==p.coefficients,
                "SC streaming norm, memory or parent preservation");
            o.workspaceBytes=x.peakEstimatedBytes-1;
            reject<std::length_error>([&]{run(hf,p,o);});
            o={};
            o.method=MRPT2Method::PartiallyContractedNEVPT2;
            const auto pc=run(hf,p,o);
            std::cout<<"PC rank "<<pc.retainedRank<<"/"<<pc.rawColumns
                     <<" correction "<<pc.correctionHartree<<"\n";
            check(pc.retainedRank==test.rank && pc.rawColumns==test.raw &&
               pc.projectionError<1.e-10 && pc.correctionHartree<=r.correctionHartree+1.e-10 &&
               std::abs(pc.sourceNormSquared-r.sourceNormSquared)<1.e-10,"PC span or nesting");
            const double pcTarget=test.atoms==0 ? (test.optimize ? -.0007494470 : -.0101847903)
                : test.atoms==4 ? -.0158359444 : test.atoms==2 ? test.sc :
                test.rank==100 ? -.0324216950 : test.optimize ? -.0379264867 : -.0559399083;
            check(std::abs(pc.correctionHartree-pcTarget)<1.e-7,"PC-NEVPT2 vs OpenMolcas");
            testCAS(hf,p,test);
        }
        std::cout<<"PT-3 through PT-7 and PT-9 molecular regression tests passed\n";
    }

    void testSectors(const Chemistry::Basis& basis) {
        Systems::Molecule atom;
        atom.atoms={*basis.FindAtomByZ(3)};
        atom.atoms[0].SetPosition({});
        atom.alphaElectrons=2;
        atom.betaElectrons=1;
        atom.Init();
        UnrestrictedHartreeFock hf;
        hf.addAsymmetry=false;
        hf.normalIterAfterDIIS=0;
        hf.Init(&atom);
        hf.Calculate();
        CIRequest req;
        req.twiceSpin=1;
        req.space={{0},{1,2},{3,4},1,0};
        auto p=CalculateCASCI(hf,req);
        MRPT2Options opts;
        opts.backend=PTBackend::Reference;
        const auto ref=run(hf,p,opts);
        opts.backend=PTBackend::Streamed;
        check(ref.correctionHartree<0. && std::abs(ref.correctionHartree-
            run(hf,p,opts).correctionHartree)<1.e-11,"Li doublet SC-NEVPT2");
        req.space.active={2,1};
        const auto rotated=CalculateCASCI(hf,req,rotate(p.orbitalsAO,2,1,.35));
        check(std::abs(ref.correctionHartree-run(hf,rotated,opts).correctionHartree)<1.e-10,
            "Li rotated open-shell SC");
        opts.frozenInactive={0};
        check(std::abs(run(hf,p,opts).correctionHartree)<1.e-10,"Li frozen core, one active electron");
        auto mol=LiH(basis);
        RestrictedHartreeFock rhf;
        runHF(rhf,mol);
        auto lih=valence();
        lih.space.frozenOrbitals={0};
        const auto fixed=CalculateCASCI(rhf,lih);
        const auto limited=run(rhf,fixed,opts);
        opts.backend=PTBackend::Reference;
        check(std::abs(limited.correctionHartree-run(rhf,fixed,opts).correctionHartree)<1.e-10 &&
            std::abs(limited.correctionHartree-run(rhf,fixed,{}).correctionHartree)>1.e-5,
            "Frozen inactive PT pairs vs frozen CASSCF rotations");
        opts.sourceThreshold=1.;
        const auto skipped=run(rhf,fixed,opts);
        check(skipped.correctionHartree==0. && skipped.classes[5].discardedNormSquared>0.,
            "PT2 source screening statistics");
        std::cout<<"PT-4 open shell, active rotations, freezing and screening passed\n";
    }

    void triplet(const Chemistry::Basis& basis) {
        // Same orbitals, two projections of a single triplet, different
        // spectator spins and opposite active orbital order.
        auto neutral=hydrogen(basis,4);
        auto polarized=hydrogen(basis,4);
        polarized.alphaElectrons=3;
        polarized.betaElectrons=1;
        polarized.Init();
        RestrictedHartreeFock rhf;
        UnrestrictedHartreeFock uhf;
        rhf.normalIterAfterDIIS=uhf.normalIterAfterDIIS=0;
        uhf.addAsymmetry=false;
        rhf.Init(&neutral);
        uhf.Init(&polarized);
        rhf.Calculate();
        uhf.Calculate();
        check(rhf.converged && uhf.converged,"H4 triplet HF references");
        CIRequest req;
        req.twiceSpin=2;
        req.space={{0},{1,2},{3},1,1};
        const auto ms0=CalculateCASCI(rhf,req);
        const auto optimized=CalculateCASSCF(rhf,req);
        req.space={{0},{2,1},{3},2,0};
        const auto ms1=CalculateCASCI(uhf,req,rhf.C);
        for (auto method : {MRPT2Method::StronglyContractedNEVPT2,
                MRPT2Method::PartiallyContractedNEVPT2, MRPT2Method::SingleStateCASPT2}) {
            MRPT2Options opts;
            opts.method=method;
            opts.backend=PTBackend::Reference;
            const auto a=run(rhf,ms0,opts);
            opts.backend=PTBackend::Streamed;
            const auto b=run(uhf,ms1,opts);
            std::cout<<"Triplet parent "<<a.parentHartree<<" correction "<<a.correctionHartree<<"\n";
            if (method==MRPT2Method::SingleStateCASPT2)
                check(std::abs(a.correctionHartree+.0336744512)<1.e-10 &&
                    std::abs(b.correctionHartree+.0336744512)<1.e-10,
                    "Triplet H4 CIonly vs OpenMolcas with corrected A-E coupling");
            const double target=method==MRPT2Method::SingleStateCASPT2 ? -.033674453458 :
                method==MRPT2Method::StronglyContractedNEVPT2 ? -.027944865618 : -.0281140991;
            check(std::abs(a.parentHartree+1.781847034709)<1.e-7 &&
                std::abs(a.correctionHartree-target)<1.e-7,"H4 triplet vs PySCF and OpenMolcas");
            const auto post=run(rhf,optimized,opts);
            const double optTarget=method==MRPT2Method::SingleStateCASPT2 ? -.0180127598 :
                method==MRPT2Method::StronglyContractedNEVPT2 ? -.0167785075 : -.0168100512;
            check(std::abs(post.parentHartree+1.8040239606)<1.e-7 &&
                std::abs(post.correctionHartree-optTarget)<1.e-7,"Optimized H4 triplet vs OpenMolcas");
            check(std::abs(a.parentHartree-b.parentHartree)<1.e-10 &&
                std::abs(a.correctionHartree-b.correctionHartree)<1.e-10 &&
                std::abs(a.sourceNormSquared-b.sourceNormSquared)<1.e-10,
                "H4 triplet PT2 spin projection or active permutation");
        }
        std::cout<<"H4 triplet spin projection and permutation tests passed\n";
    }

    // Isolate the matrix element affected by OpenMolcas !992. The triplet
    // reference has i doubly occupied and t,u alpha. E_ti moves only beta
    // (class A), then E_ai moves only alpha (class E). Each vector is a
    // unit determinant. In sorted spin slots the A -> E substitution is +1.
    void aeCoupling() {
        const ActiveSpace s={{0},{1,2},{3},2,0};
        const CI::Space parent(s,nullptr);
        const VectorXd root=VectorXd::Ones(1);
        PT::Integrals a;
        a.m=4;
        a.inactive=1;
        a.k=2;
        a.f=Eigen::Vector4d(0.,2.,1.5,4.).asDiagonal();
        a.f(0,3)=a.f(3,0)=.5;
        a.f0=3.5;
        // Supply a unit source in each of these rows, independent of ERIs.
        // F-F0 closes on this pair, with diagonal gaps 2 and 6. The exact
        // solution to [[2, .5], [.5, 6]] t = -[1, 1] is [-22, -6]/47.
        PT::Reference ref;
        ref.alphaCount=4;
        ref.source=VectorXd::Zero(16);
        ref.source[PT::rank({0,1,2,5},4,4)]=1.;
        ref.source[PT::rank({1,2,3,5},4,4)]=1.;
        MRPT2Options opts;
        opts.method=MRPT2Method::SingleStateCASPT2;
        for (auto backend : {PTBackend::Reference,PTBackend::Streamed}) {
            MRPT2State out;
            out.backend=opts.backend=backend;
            PT::caspt2({a,parent,s,root,ref,opts,out});
            check(std::abs(out.classes[0].correctionHartree+22./47.)<1.e-12 &&
                  std::abs(out.classes[4].correctionHartree+6./47.)<1.e-12 &&
                  std::abs(out.correctionHartree+28./47.)<1.e-12,
                  "CASPT2 A-E matrix element must equal f_ai");
        }
        std::cout<<"CASPT2 analytic A-E normalization passed on both backends\n";
    }

    void fragments(const Chemistry::Basis& basis) {
        // Two inequivalent H2 fragments. Each contributes its occupied
        // orbital to the active space. Keep the virtuals external.
        auto corrections=[&](std::vector<double> positions) {
            Systems::Molecule mol;
            for (double z : positions) {
                mol.atoms.push_back(*basis.FindAtomByZ(1));
                mol.atoms.back().SetPosition({0.,0.,z});
            }
            const int n=int(positions.size()/2);
            mol.alphaElectrons=mol.betaElectrons=n;
            mol.Init();
            RestrictedHartreeFock hf;
            hf.initGuess=1.75;
            hf.alpha=.3;
            hf.UseDIIS=false;
            hf.normalIterAfterDIIS=0;
            hf.Init(&mol);
            hf.Calculate();
            check(hf.converged,"Separated-fragment RHF failed");
            CIRequest req;
            req.space=CI::allActive(n,n,n);
            for (int j=n;j<2*n;++j) req.space.external.push_back(j);
            const auto p=CalculateCASCI(hf,req);
            MRPT2Options opts;
            const double sc=run(hf,p,opts).correctionHartree;
            opts.method=MRPT2Method::SingleStateCASPT2;
            return Eigen::Vector2d(sc,run(hf,p,opts).correctionHartree);
        };
        const Eigen::Vector2d diff=corrections({0.,1.4,100.,101.7})-corrections({0.,1.4})-corrections({0.,1.7});
        std::cout<<"Separated H2 + H2 SC / CASPT2 deviations "<<diff.transpose()<<"\n";
        check(diff.norm()<1.e-8,"Nonadditive H2 fragment limit");
    }

    void splitValence(const std::filesystem::path& directory) {
        Chemistry::Basis basis;
        basis.Load((directory/"6-31g.1.nw").string());
        UnrestrictedHartreeFock hf;
        hf.alpha=.3;
        hf.initGuess=1.75;
        hf.normalIterAfterDIIS=0;
        hf.addAsymmetry=false;
        Systems::Molecule mol;
        auto reference=[&](int a,int b,double r) {
            mol.atoms={*basis.FindAtomByZ(a),*basis.FindAtomByZ(b)};
            mol.atoms[0].SetPosition({});
            mol.atoms[1].SetPosition({0.,0.,r});
            mol.alphaElectrons=(a+b+1)/2;
            mol.betaElectrons=(a+b)/2;
            mol.Init();
            hf.Init(&mol);
            hf.Calculate();
            check(hf.converged,"Open-shell 6-31G PT2 reference");
        };
        // The small discarded source is consistent with the squared metric
        // threshold. Compare the energy with a tighter contraction.
        reference(8,1,1.8);
        CIRequest req;
        req.space={{0,1},{2,3,4,5,6},{7,8,9,10},3,2};
        req.twiceSpin=1;
        req.stateCount=4;
        const auto oh=CalculateCASCI(hf,req);
        MRPT2Options opts;
        opts.method=MRPT2Method::PartiallyContractedNEVPT2;
        opts.parentColumns={3};
        const auto pc=CalculateMRPT2(hf,oh,ParentMethod::CASCI,{},opts).front();
        opts.metricAbsolute=opts.metricRelative=1.e-14;
        const auto tight=CalculateMRPT2(hf,oh,ParentMethod::CASCI,{},opts).front();
        check(pc.projectionError<1.e-5 && std::abs(pc.totalHartree-tight.totalHartree)<1.e-7,
            "OH 6-31G PC-NEVPT2 contraction lost significant source");

        // The second CAS doublet becomes the lowest corrected state. The
        // 1 -> 5 transition must be built with a different lower CI vector.
        reference(7,8,2.18);
        CISettings ci;
        ci.inactive={0,1,2,3,4,5};
        ci.active={6,7,8};
        ci.correction=MRPT2Method::StronglyContractedNEVPT2;
        CISummary info;
        constexpr auto method=PostHFMethod::CASCI;
        const auto spectrum=PostHFSpectrum(hf,method,{2,0.},ci,&info);
        const auto parent=CalculateCIParents(hf,method,ci,0);
        const auto dipole=CITransition(hf,parent,1,5);
        check(info.corrections.size()>=6 && info.corrections[1].correctedIndex==0 &&
            info.lowestHartree==info.corrections[1].totalHartree &&
            spectrum.transitions.size()==2 && spectrum.transitions[1].lowerState==0 &&
            spectrum.transitions[1].upperState==5 &&
            std::abs(spectrum.transitions[1].energy-(info.corrections[5].totalHartree-info.lowestHartree))<1.e-10 &&
            std::abs(spectrum.transitions[1].getDipoleStrength()-dipole.getDipoleStrength())<1.e-9,
            "Reordered NO 6-31G SC-NEVPT2 transition");
        CISequencePoint point{};
        const double gap=PostHFScanEnergy(hf,method,1,ci,CIScanQuantity::Gap,&point);
        check(point.lowerPT.parentColumn==1 && point.upperPT.parentColumn==0 &&
            std::abs(gap-spectrum.transitions[0].energy)<1.e-10,
            "Reordered NO SC-NEVPT2 scan");
        std::cout<<"OH PC-NEVPT2 metric and reordered NO SC-NEVPT2 in 6-31G passed\n";
    }

    void metricTest() {
        MatrixXd D(2,2);
        D<<2.,.5,.5,1.;
        const Eigen::Vector2d v(.3,-.2);
        MRPT2Options opts;
        opts.method=MRPT2Method::SingleStateCASPT2;
        for (int permutation=0;permutation<2;++permutation) {
            MatrixXd B(2,3);
            B<<1.,0.,1.,0.,1.,1.;
            if (permutation) { B.col(2)*=7.; B.col(0).swap(B.col(2)); }
            double cutoff=0.;
            const auto U=PT::orthogonalize(B,opts,cutoff);
            check(U.cols()==2 && (U.transpose()*U).isIdentity(1.e-12),"Redundant PT2 generators");
            int j=0;
            const double values[]={-.131428571429,-.126709966562,-.131022322198};
            for (auto shift : {ShiftKind::None,ShiftKind::Real,ShiftKind::SpectralImaginary}) {
                opts.shift=shift;
                opts.shiftHartree=shift==ShiftKind::None ? 0. : .2;
                MRPT2State out;
                const auto t=PT::solve([&](const VectorXd& x)->VectorXd {
                    return U.transpose()*D*U*x;
                },U.transpose()*v,opts,out,nullptr);
                check(std::abs(out.correctionHartree-values[j++])<1.e-12,"PT2 scaled metric invariance");
                if (shift==ShiftKind::None)
                    check((U*t-Eigen::Vector2d(-8./35.,11./35.)).norm()<1.e-12,"Physical PT2 amplitudes");
            }
        }
        std::cout<<"PT-5 rank-deficient metric, rescaled and permuted generators passed\n";
    }
}

void runMRPT2Tests(const std::filesystem::path& sto) {
    Chemistry::Basis basis;
    basis.Load(sto.string());
    std::cout<<std::setprecision(13);
    testParent(basis);
    TestMRPT2Integrals(sto.string());
    std::cout<<"PT-1 integral and Fock tests passed\n";
    testProjection(basis);
    testSectors(basis);
    metricTest();
    aeCoupling();
    testMolecules(basis);
    triplet(basis);
    fragments(basis);
    TestMRPT2Solver();
    TestMRPT2Adapters(basis);
    splitValence(sto.parent_path());
}

void benchmarkMRPT2(const std::filesystem::path& sto,bool streamed) {
    Chemistry::Basis basis;
    basis.Load(sto.string());
    auto chain=hydrogen(basis,8);
    RestrictedHartreeFock hf;
    hf.normalIterAfterDIIS=0;
    hf.Init(&chain);
    hf.Calculate();
    auto req=valence();
    req.space={{0,1},{2,3,4,5},{6,7},2,2};
    const auto p=CalculateCASCI(hf,req);
    std::cout<<std::setprecision(12)<<"H8/STO-3G 1.8 bohr CASCI(4,4) parent "<<p.totalHartree[0]
             <<(streamed ? " streamed" : " reference")<<"\n";
    MRPT2Options opts;
    opts.backend=streamed ? PTBackend::Streamed : PTBackend::Reference;
    for (auto method : {MRPT2Method::StronglyContractedNEVPT2, MRPT2Method::PartiallyContractedNEVPT2,
                        MRPT2Method::SingleStateCASPT2}) {
        opts.method=method;
        const auto start=PT::Clock::now();
        const auto state=run(hf,p,opts);
        const double elapsed=PT::seconds(start);
        const double target=method==MRPT2Method::SingleStateCASPT2 ? -.056290934735264
            : method==MRPT2Method::StronglyContractedNEVPT2 ? -.059559205922574 : -.0601324586;
        check(std::abs(p.totalHartree[0]+4.240012232013774)<1.e-8 &&
              std::abs(state.correctionHartree-target)<1.e-8,"H8 benchmark regression");
        if (method==MRPT2Method::SingleStateCASPT2)
            check(std::abs(state.correctionHartree+.0562909349)<1.e-10,
                "H8 CIonly vs OpenMolcas with corrected A-E coupling");
        const auto name=method==MRPT2Method::SingleStateCASPT2 ? "CASPT2" :
            method==MRPT2Method::StronglyContractedNEVPT2 ? "SC" : "PC";
        std::cout<<name<<" E2="<<state.correctionHartree<<" rows="<<state.candidateRows
                 <<" rank="<<state.retainedRank<<"/"<<state.rawColumns
                 <<" residual="<<state.residual<<" iterations="<<state.iterations
                 <<" transform="<<state.transformSeconds<<" source="<<state.sourceSeconds
                 <<" solve="<<state.solveSeconds<<" elapsed="<<elapsed
                 <<" estimate_MiB="<<state.peakEstimatedBytes/1048576.;
#if defined(_WIN32) && PSAPI_VERSION >= 2
        PROCESS_MEMORY_COUNTERS counters{};
        if (GetProcessMemoryInfo(GetCurrentProcess(), &counters, sizeof(counters)))
            std::cout<<" peak_process_MiB="<<counters.PeakWorkingSetSize/1048576.;
#endif
        std::cout<<"\n";
    }
}
