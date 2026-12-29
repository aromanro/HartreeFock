#pragma once

#include "CASSCF.h"
#include "CIDetail.h"
#include "CITracking.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace CASSCFTests {
    using namespace HartreeFock;
    using Eigen::MatrixXd;
    using Eigen::VectorXd;

    inline void check(bool valid, const char* message)
    {
        if (!valid) throw std::runtime_error(message);
    }

    inline Systems::Molecule LiH(const Chemistry::Basis& basis, double distance = 3.)
    {
        Systems::Molecule mol;
        mol.atoms = { *basis.FindAtomByZ(3), *basis.FindAtomByZ(1) };
        mol.atoms[0].SetPosition({ 0., 0., 0. });
        mol.atoms[1].SetPosition({ 0., 0., distance });
        mol.alphaElectrons = mol.betaElectrons = 2;
        mol.Init();
        return mol;
    }

    inline void runHF(RestrictedHartreeFock& hf, Systems::Molecule& mol)
    {
        hf.alpha = .3;
        hf.initGuess = 1.75;
        hf.normalIterAfterDIIS = 0;
        hf.Init(&mol);
        hf.Calculate();
        check(hf.converged && hf.C.cols() == 6, "LiH/STO-3G CASSCF reference failed");
    }

    inline CIRequest valence()
    {
        CIRequest req;
        req.space = { {0}, {1,2}, {3,4,5}, 1, 1 };
        req.twiceSpin = 0;
        return req;
    }

    inline MatrixXd rotate(MatrixXd c, int t, int p, double theta)
    {
        const VectorXd old = c.col(p);
        c.col(p) = std::cos(theta) * old + std::sin(theta) * c.col(t);
        c.col(t) = std::cos(theta) * c.col(t) - std::sin(theta) * old;
        return c;
    }

    // Four spatial orbitals from the independent synthetic example in
    // Section 11.1. The nonzero off-block integrals survive differentiation.
    inline void syntheticGradient(bool averaged)
    {
        MatrixXd h(4,4);
        h << -2., .1, .2, .3,
             .1, -.2, 0., -.4,
             .2, 0., .2, .5,
             .3, -.4, .5, 2.;
        auto pair = [](int p, int q) {
            if (p > q) std::swap(p,q);
            if (p == 1 && q == 2) return 0;
            if (p == 1 && q == 3) return 1;
            if (p == 2 && q == 3) return 2;
            return -1;
        };
        auto eri = [&](int p, int q, int r, int s) {
            const double data[3][3] = { {.3,.1,.2}, {.1,.3,0.}, {.2,0.,.3} };
            const int a = pair(p,q), b = pair(r,s);
            return a < 0 || b < 0 ? 0. : data[a][b];
        };
        CIIntegrals integrals;
        integrals.core = -4.;
        integrals.h = h.block(1,1,2,2);
        integrals.eri = MatrixXd::Zero(4,4);
        for (int p : {1,2}) for (int q : {1,2})
            integrals.eri(p,q) = eri(1,2,1,2);
        CIRequest req;
        req.space = { {0}, {1,2}, {3}, 1, 1 };
        req.stateCount = 0;
        const auto all = SolveCI(integrals, req);
        const Eigen::Vector4d expected(-4.5,-4.3,-3.7,-3.5);
        check(all.totalHartree.isApprox(expected,1.e-12), "Wrong four-orbital CI eigenvalues");
        const auto density = ComputeCIDensity(all,0,0,true);
        check(std::abs(density.one(0,0)-1.8) < 1.e-12 &&
              std::abs(density.pair(1,1)+.6) < 1.e-12, "Synthetic CAS density convention");
        auto verify = [&](const CIResult& result, const std::vector<double>& weights,
                          const std::vector<double>& values) {
            const auto g = CASSCFGradient(result,h,eri,weights);
            const std::vector<std::pair<int,int>> planes{ {1,0},{2,0},{3,0},{3,1},{3,2} };
            check(g.planes == planes && g.values.isApprox(Eigen::Map<const VectorXd>(values.data(),5),1.e-11),
                "Incorrect synthetic CASSCF orbital derivatives");
        };
        if (averaged) {
            req.twiceSpin = 0;
            const auto singlets = SolveCI(integrals,req);
            verify(singlets,{1.,1.},{.12,.56,1.20,-1.04,.64});
            verify(all,{1.,1.},{.12,.56,1.20,-1.44,.44});
        } else {
            verify(all,{1.},{.04,.72,1.20,-1.68,.08});
        }
    }

    inline void gradients(const Chemistry::Basis& basis)
    {
        syntheticGradient(false);
        auto mol = LiH(basis);
        RestrictedHartreeFock hf;
        runHF(hf,mol);
        // Break axial symmetry to make all three blocks observable.
        MatrixXd c = rotate(rotate(rotate(hf.C,3,1,.08),5,0,-.04),4,2,.05);
        const MatrixXd h = c.transpose()*hf.h*c;
        const auto eri = hf.integralsRepository.TransformSpatialIntegrals(c);
        auto req = valence();
        const auto ci = CalculateCASCI(hf,req,c);
        const auto g = CASSCFGradient(ci,h,eri);
        check(g.planes.size() == 11, "Wrong LiH CASSCF rotation count");
        const CI::Space space(req.space,nullptr);
        const auto root = ci.coefficients.col(0);
        for (Eigen::Index i = 0; i < g.values.size(); ++i) {
            const auto [t,p] = g.planes[i];
            auto energy = [&](double theta) {
                const auto orbitals = rotate(c,t,p,theta);
                const auto ints = CI::transform(hf,orbitals,req.space,CIWorkspaceLimit(req));
                const double fixed = root.dot(CI::dense(ints,space)*root);
                const double relaxed = CalculateCASCI(hf,req,orbitals).totalHartree[0];
                return Eigen::Vector2d(fixed,relaxed);
            };
            for (double step : {1.e-4,1.e-5}) {
                const Eigen::Vector2d fd = (energy(step) - energy(-step)) / (2.*step);
                check((fd.array()-g.values[i]).abs().maxCoeff() < 1.e-7,
                    "LiH fixed and relaxed finite-difference CASSCF gradient");
            }
        }
        // A doubly occupied one-orbital CAS must give 4 F_ai at arbitrary C.
        req.space = { {0}, {1}, {2,3,4,5}, 1, 1 };
        const auto closed = CalculateCASCI(hf,req,c);
        const auto rhf = CASSCFGradient(closed,h,eri);
        check(rhf.planes.size()==8, "Saturated CAS contains redundant rotations");
        for (Eigen::Index z=0; z<rhf.values.size(); ++z) {
            const auto [a,i] = rhf.planes[z];
            double F = h(a,i);
            for (int j : {0,1}) F += 2.*eri(a,i,j,j)-eri(a,j,j,i);
            check(std::abs(rhf.values[z]-4.*F) < 1.e-10, "Closed-shell orbital gradient limit");
        }
    }
}

inline void checkCIGradients(const Chemistry::Basis& basis)
{
    CASSCFTests::gradients(basis);
}

inline void checkCASSCF(const Chemistry::Basis& basis)
{
    using namespace CASSCFTests;
    auto mol = LiH(basis);
    RestrictedHartreeFock hf;
    runHF(hf,mol);
    const MatrixXd c0 = hf.C;
    const auto req = valence();
    const auto ci = CalculateCASCI(hf,req);
    auto verify = [&](const CIResult& result) {
        // PySCF direct_spin0, see tests/ci_reference.py.
        std::cout << "LiH CASSCF(2,2): " << result.objective << ", |g|=" << result.gradientNorm
                  << ", accepted=" << result.acceptedSteps << ", rejected=" << result.rejectedSteps << '\n';
        check(std::abs(result.objective+7.881214343110356) < 3.e-7 &&
            result.gradientNorm < 1.e-6 && result.acceptedSteps > 0 &&
            result.objectiveHistory.size() == static_cast<size_t>(result.acceptedSteps)+1 &&
            result.objective <= ci.totalHartree[0]+1.e-10 &&
            std::abs(result.objective-result.totalHartree[0]) < 1.e-10 &&
            (result.orbitalsAO.transpose()*hf.GetOverlapMatrix().matrix*result.orbitalsAO).isIdentity(1.e-9) &&
            hf.C == c0, "CASSCF energy, stationarity or parent preservation");
        for (size_t j=1; j<result.objectiveHistory.size(); ++j)
            check(result.objectiveHistory[j] <= result.objectiveHistory[j-1]+1.e-13,
                  "CASSCF accepted a non-descending step");
    };
    const auto opt = CalculateCASSCF(hf,req);
    verify(opt);
    check(CalculateFCI(hf).totalHartree[0] <= opt.totalHartree[0]+1.e-10, "CASSCF below FCI");
    auto otherRoots = req;
    otherRoots.stateCount = 2;
    otherRoots.twiceSpin.reset();
    CASSCFOptions ground;
    ground.weights = {1.,0.};
    const auto unweighted = CalculateCASSCF(hf,otherRoots,ground);
    check(std::abs(unweighted.objective-opt.objective)<1.e-9 &&
        unweighted.totalHartree.size()==2, "Unweighted CASSCF roots changed the ground-state objective");

    CASSCFOptions restart;
    restart.initialOrbitals = rotate(c0,5,0,.03);
    restart.initialStep = .4;
    restart.minimumOverlap = .999; // force rollback even with preconditioned steps
    const auto different = CalculateCASSCF(hf,req,restart);
    verify(different);
    check(different.rejectedSteps > 0, "Perturbed LiH did not exercise orbital rollback");

    auto fixed = req;
    fixed.space.frozenOrbitals = {0,1,2};
    const auto frozen = CalculateCASSCF(hf,fixed);
    check(frozen.iterations == 0 && frozen.orbitalsAO == c0 &&
          std::abs(frozen.objective-ci.totalHartree[0]) < 1.e-12, "All-frozen CASSCF changed CASCI");
    fixed.space.frozenOrbitals = {0};
    const auto core = CalculateCASSCF(hf,fixed);
    check(core.orbitalsAO.col(0).isApprox(c0.col(0),1.e-10) &&
          core.objective >= opt.objective-1.e-9 &&
          core.objective <= ci.totalHartree[0]+1.e-10, "Frozen-core CASSCF failed");
    auto full = req;
    full.space = {{},{0,1,2,3,4,5},{},2,2};
    const auto all = CalculateCASSCF(hf,full);
    check(all.iterations == 0 && std::abs(all.objective - CalculateFCI(hf).totalHartree[0]) < 1.e-10,
          "All-active CASSCF changed FCI");

    Systems::Molecule h4;
    for (Vector3D<double> position : {Vector3D<double>(0.,0.,0.), {1.6,.2,-.3},
            {-.4,2.,.7}, {.6,.4,1.8}}) {
        h4.atoms.push_back(*basis.FindAtomByZ(1));
        h4.atoms.back().SetPosition(position);
    }
    h4.alphaElectrons = h4.betaElectrons = 2;
    h4.Init();
    RestrictedHartreeFock parent;
    parent.normalIterAfterDIIS = 0;
    parent.Init(&h4);
    parent.Calculate();
    auto asym = req;
    asym.space.external = {3};
    const auto four = CalculateCASSCF(parent,asym);
    std::cout << "H4 CASSCF(2,2): " << four.objective << ", |g|=" << four.gradientNorm << '\n';
    check(std::abs(four.objective+1.8783229347500137)<3.e-7 &&
        four.gradientNorm<1.e-6, "H4 CASSCF vs PySCF");

    bool failed = false;
    restart.maxIterations = 1;
    try { CalculateCASSCF(hf,req,restart); } catch (const std::runtime_error&) { failed = true; }
    check(failed && hf.C == c0, "CASSCF failed to report iteration limit or changed HF orbitals");
    failed = false;
    hf.terminate = true;
    try { CalculateCASSCF(hf,req); } catch (const std::runtime_error&) { failed = true; }
    check(failed && hf.C == c0, "CASSCF cancellation ignored");
}

inline void checkStateAveraging(const Chemistry::Basis& basis)
{
    using namespace CASSCFTests;
    syntheticGradient(true);

    // One electron in a degenerate pair. Rotating the eigenvectors changes
    // individual overlaps but cannot change the whole equally weighted space.
    CIResult old;
    old.space = {{},{0,1},{},1,0};
    old.orbitalsAO = old.coefficients = MatrixXd::Identity(2,2);
    old.spinSquared = VectorXd::Constant(2,.75);
    auto mixed = old;
    mixed.coefficients = rotate(old.coefficients,1,0,std::atan(1.));
    const auto cluster = MatchCIStates(old,mixed,old.orbitalsAO);
    check(cluster.ambiguous[0] && cluster.ambiguous[1] &&
        CIEnsembleOverlap(cluster.overlaps,Eigen::Vector2d(1.,1.))>.99999999 &&
        CIEnsembleOverlap(cluster.overlaps,Eigen::Vector2d(2.,1.))<.71,
        "Degenerate state subspace tracking failed");
    // In a two-state avoided crossing the adiabatic energies remain ordered
    // while the largest overlaps between opposite sides reverse the labels.
    auto avoided = [&](double x) {
        CIIntegrals model;
        model.h.resize(2,2);
        model.h << x,.03,.03,-x;
        model.eri = MatrixXd::Zero(4,4);
        CIRequest req;
        req.space = old.space;
        req.stateCount = 2;
        auto point = SolveCI(model,req);
        point.orbitalsAO = old.orbitalsAO;
        return point;
    };
    const auto left = avoided(-.2);
    auto right = avoided(.2);
    const auto crossing = MatchCIStates(left,right,old.orbitalsAO);
    check(crossing.current==std::vector<int>{1,0} && !crossing.ambiguous[0] &&
        !crossing.ambiguous[1], "State character assignment failed at a crossing");
    AlignCIPhases(right,crossing);
    check(left.coefficients.col(0).dot(right.coefficients.col(1))>0. &&
        left.coefficients.col(1).dot(right.coefficients.col(0))>0.,
        "CI phase alignment failed at a crossing");

    // Rotate only the inactive orbital. The determinants must include that
    // overlap for both spins, even when the CI vectors themselves are identical.
    CIResult core;
    core.space = {{0},{1,2},{3},1,1};
    core.orbitalsAO = MatrixXd::Identity(4,4);
    core.coefficients = Eigen::Vector4d(1.,0.,0.,0.);
    core.spinSquared = VectorXd::Zero(1);
    auto tilted = core;
    tilted.orbitalsAO = rotate(core.orbitalsAO,3,0,.4);
    const auto coreMatch = MatchCIStates(core,tilted,core.orbitalsAO);
    check(std::abs(coreMatch.inactiveOverlap-std::cos(.4))<1.e-12 &&
        std::abs(coreMatch.overlaps(0,0)-std::pow(std::cos(.4),2))<1.e-12,
        "CI tracking omitted the inactive pair");

    // Lithium's three lowest P doublets span the same subspace after an
    // arbitrary change of orbital frame. Their individual eigenvectors need
    // not be the same. Unequal alpha and beta string counts test both minors.
    Systems::Molecule atom;
    atom.atoms = {*basis.FindAtomByZ(3)};
    atom.atoms.front().SetPosition({});
    atom.alphaElectrons = 2;
    atom.betaElectrons = 1;
    atom.Init();
    UnrestrictedHartreeFock uhf;
    uhf.addAsymmetry = false;
    uhf.normalIterAfterDIIS = 0;
    uhf.Init(&atom);
    uhf.Calculate();
    CIRequest li;
    li.space = {{},{0,1,2,3,4},{},2,1};
    li.twiceSpin = 1;
    li.stateCount = 4;
    const auto p1 = CalculateCASCI(uhf,li);
    const auto p2 = CalculateCASCI(uhf,li,rotate(rotate(p1.orbitalsAO,2,0,.4),4,3,.6));
    const auto manifold = MatchCIStates(p1,p2,uhf.GetOverlapMatrix().matrix);
    check(CIEnsembleOverlap(manifold.overlaps,Eigen::Vector4d(2.,1.,1.,1.))>.99999999,
        "Rotated Li doublet manifold lost CI character");

    auto mol = LiH(basis);
    RestrictedHartreeFock hf;
    runHF(hf,mol);
    auto req = valence();
    req.wantTransitionMoments = true;
    req.stateCount = 2;
    CASSCFOptions opt;
    opt.weights = {1.,1.};
    const auto a = CalculateCASSCF(hf,req,opt);
    auto verify = [&](const CIResult& result, double ground, double excited, double strength) {
        check(result.spectrum.transitions.size()==1, "Missing SA-CASSCF transition");
        const auto& line = result.spectrum.transitions.front();
        std::cout << "LiH SA-CASSCF(2,2): " << result.totalHartree.transpose() << ", f="
                  << line.getOscillatorStrength() << ", |g|=" << result.gradientNorm << '\n';
        check(std::abs(result.totalHartree[0]-ground)<3.e-7 &&
            std::abs(result.totalHartree[1]-excited)<3.e-7 &&
            std::abs(result.objective-(ground+excited)/2.)<3.e-7 &&
            result.gradientNorm<opt.gradientTolerance && result.spinSquared.norm()<1.e-8 &&
            std::abs(line.getOscillatorStrength()-strength)<1.e-5,
            "LiH SA-CASSCF energies or strength differ from PySCF");
    };
    verify(a,-7.855164778911,-7.725588466719,.07683971089794381);
    const auto S = CICrossOverlap(mol,mol);
    check(S.isApprox(hf.GetOverlapMatrix().matrix,1.e-11) &&
        MatchCIStates(a,a,S).overlaps.isIdentity(1.e-9), "Same-geometry CI overlaps");
    auto flipped = a;
    flipped.coefficients.col(1) *= -1.;
    flipped.spectrum.transitions.front() = CITransition(hf,flipped,0,1);
    AlignCIPhases(flipped,MatchCIStates(a,flipped,S));
    const auto& original = a.spectrum.transitions.front();
    check(flipped.coefficients==a.coefficients &&
          std::abs(original.transitionDipole*flipped.spectrum.transitions.front().transitionDipole-
              original.getDipoleStrength())<1.e-12, "CI phase change lost the signed transition moment");

    auto mol2 = LiH(basis,3.1);
    RestrictedHartreeFock hf2;
    runHF(hf2,mol2);
    const auto crossAO = CICrossOverlap(mol,mol2);
    check(crossAO.isApprox(CICrossOverlap(mol2,mol).transpose(),1.e-11),
        "Cross-geometry overlap reciprocity");
    opt.initialOrbitals = TransportCIOrbitals(a.orbitalsAO,hf2.C,crossAO);
    auto b = CalculateCASSCF(hf2,req,opt);
    verify(b,-7.853203247505,-7.726957978916,.08479905831613878);
    const auto match = MatchCIStates(a,b,crossAO);
    check(match.current==std::vector<int>{0,1} && match.activeOverlap>.95 &&
          match.inactiveOverlap>.95 && match.overlaps.diagonal().cwiseAbs().minCoeff()>.95 &&
          !match.ambiguous[0] && !match.ambiguous[1], "LiH scan lost state continuity");
    AlignCIPhases(b,match);
    check(a.spectrum.transitions.front().transitionDipole*b.spectrum.transitions.front().transitionDipole>0.,
        "Discontinuous LiH transition moment");
    bool failed = false;
    try { MatchCIStates(a,b,crossAO,nullptr,64); } catch (const std::length_error&) { failed=true; }
    check(failed,"CI tracking exceeded workspace limit");
    opt.weights={-1.,2.};
    failed=false;
    try { CalculateCASSCF(hf2,req,opt); } catch (const std::invalid_argument&) { failed=true; }
    check(failed,"Negative CASSCF weight accepted");
}

inline void checkSelectiveCASSCF(const Chemistry::Basis& basis)
{
    using namespace CASSCFTests;
    auto mol = LiH(basis);
    RestrictedHartreeFock hf;
    runHF(hf,mol);
    auto req = valence();
    req.stateCount = 2;
    req.wantTransitionMoments = true;
    CASSCFOptions options;
    options.weights = {1.,1.};
    req.selective = false;
    const auto full = CalculateCASSCF(hf,req,options);
    req.selective = true;
    const auto small = CalculateCASSCF(hf,req,options);
    check(std::abs(full.objective-small.objective)<1.e-10 &&
        (full.totalHartree-small.totalHartree).norm()<1.e-7 &&
        full.gradientNorm<options.gradientTolerance && small.gradientNorm<options.gradientTolerance &&
        MatchCIStates(full,small,hf.GetOverlapMatrix().matrix).activeOverlap>.9999999,
        "Full and selective CASSCF stationary solutions differ");
    const auto f1 = full.spectrum.transitions.at(0).getOscillatorStrength();
    const auto f2 = small.spectrum.transitions.at(0).getOscillatorStrength();
    check(std::abs(f1-f2)<1.e-6, "Full and selective CASSCF strengths differ");
    // CASCI fits, but the two-particle density tiles and optimizer do not.
    req.workspaceBytes = 8192;
    bool failed=false;
    try { CalculateCASSCF(hf,req,options); } catch (const std::length_error&) { failed=true; }
    check(failed,"CASSCF missed orbital workspace limit");
}
