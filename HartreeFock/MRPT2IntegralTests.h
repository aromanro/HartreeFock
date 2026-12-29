#pragma once

#include "Basis.h"
#include "CASSCFTests.h"
#include "MRPT2Integrals.h"

inline void TestMRPT2Integrals(const std::string& path)
{
    using namespace CASSCFTests;
    Chemistry::Basis basis;
    basis.Load(path);
    check(basis.Supports(3,1), "PT2 tests need STO-3G lithium and hydrogen");
    auto mol = LiH(basis);
    RestrictedHartreeFock hf;
    runHF(hf,mol);

    // PySCF 2.15.1 CASCI(2,2), STO-3G, 3 bohr. Evaluate trace(D F)
    // in the AO basis via mc.make_rdm1() and mc.get_fock().
    const auto lih = CalculateCASCI(hf,valence());
    const auto state = PT::integrals(hf,lih,ComputeCIDensity(lih,0,0).one,{},false,1 << 20);
    check(std::abs(state.f0 + 5.270195465804855) < 3.e-7 &&
        std::abs(state.f(0,0) + 2.34825925156846) < 3.e-7 &&
        std::abs(state.f(3,3) - .16383056844730) < 3.e-7 &&
        std::abs(state.f(5,5) - .55031437573832) < 3.e-7,
        "PT2 CASCI Fock expectation or spectator energies differ from PySCF");

    // Empty active sector and two inactive pairs give the RHF operator.
    // Permute both lists and rotate both semicanonical blocks.
    CIResult parent;
    parent.space = {{0,1}, {4,3}, {2,5}, 0,0};
    parent.orbitalsAO = hf.C;
    const MatrixXd zero = MatrixXd::Zero(2,2);
    const auto budget = PT::integralBytes(6,2,2,false);
    const auto rhf = PT::integrals(hf,parent,zero,{},false,budget);
    const auto& F = rhf.f;
    check(std::abs(F(0,1)) < 1.e-11 && std::abs(F(4,5)) < 1.e-11 &&
        std::abs(F(0,0) - hf.eigenvals[0]) < 1.e-6 &&
        std::abs(F(1,1) - hf.eigenvals[1]) < 1.e-6 &&
        std::abs(rhf.f0 - 2.*(F(0,0) + F(1,1))) < 1.e-11,
        "PT2 RHF Fock limit");
    parent.space.inactive = {1,0};
    parent.space.external = {5,2};
    parent.orbitalsAO = rotate(rotate(hf.C,1,0,.37),5,2,-.26);
    const auto other = PT::integrals(hf,parent,zero,{},false,budget);
    check((F.diagonal() - other.f.diagonal()).norm() < 1.e-10 &&
        std::abs(other.active.core - rhf.active.core) < 1.e-10 &&
        (other.active.h - rhf.active.h).norm() < 1.e-10,
        "PT2 changed after rotations inside inactive and external spaces");
    const auto frozen = PT::integrals(hf,parent,zero,{0},false,budget);
    check(frozen.C.col(0) == parent.orbitalsAO.col(0) && frozen.C.col(1) == parent.orbitalsAO.col(1)
        && std::abs(frozen.f0 - rhf.f0) < 1.e-10 && std::abs(frozen.f(0,1)) > 1.e-3,
        "PT2 frozen partition changed the reference potential or mixed blocks");

    // Independently form the generalized Fock in the final MO frame,
    // with an off-diagonal density and no assumption on parent list order.
    CIRequest req = valence();
    req.space.active = {2,1};
    req.space.external = {4,5,3};
    auto C = rotate(rotate(rotate(hf.C,3,1,.15),5,0,.08),1,2,-.42);
    const auto ci = CalculateCASCI(hf,req,C);
    const auto gamma = ComputeCIDensity(ci,0,0).one;
    const auto a = PT::integrals(hf,ci,gamma,{},false,budget);
    const auto v = hf.integralsRepository.TransformSpatialIntegrals(a.C);
    MatrixXd D = MatrixXd::Zero(6,6);
    D(0,0) = 2.;
    D.block(1,1,2,2) = gamma;
    MatrixXd ref = a.C.transpose() * hf.h * a.C;
    for (int p = 0; p < 6; ++p)
        for (int q = 0; q < 6; ++q)
            for (int r = 0; r < 3; ++r)
                for (int s = 0; s < 3; ++s)
                    ref(p,q) += D(r,s) * (v(p,q,r,s) - .5 * v(p,r,q,s));
    const auto active = CI::transform(hf,C,req.space,1 << 20);
    check(a.C.col(1) == C.col(2) && a.C.col(2) == C.col(1) &&
        (a.f - ref).norm() < 1.e-10 && std::abs(a.f0 - (ref.array() * D.array()).sum()) < 1.e-10 &&
        std::abs(a.active.core-active.core) < 1.e-10 &&
        (a.active.h-active.h).norm() < 1.e-10 && (a.active.eri-active.eri).norm() < 1.e-10,
        "PT2 semicanonical operator, active tensor or local orbital order");
    // Compare every retained orientation with the reference, including
    // exchanges, diagonal pairs and terms with two distinct virtuals.
    const auto bytes = PT::integralBytes(6,1,2,true);
    const auto b = PT::integrals(hf,ci,gamma,{},true,bytes);
    check(bytes < PT::integralBytes(6,1,2,false) && b.mixed.size() == 120 &&
        (b.f - a.f).norm() < 1.e-11 && std::abs(b.active.core-a.active.core) < 1.e-11 &&
        (b.active.h-a.active.h).norm() < 1.e-11 && (b.active.eri-a.active.eri).norm() < 1.e-11,
        "PT2 selective storage, Fock or reduction");
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int p = 0; p < 6; ++p)
                for (int q = 0; q < 6; ++q)
                    check(std::abs(v(i,p,j,q) - b.eri(p,i,q,j)) < 1.e-11 &&
                        b.eri(i,p,j,q) == b.eri(q,j,p,i), "PT2 selective mixed ERI");
    try {
        b.eri(3,4,0,1);
        throw std::runtime_error("PT2 selective storage allowed an invalid pair");
    } catch (const std::logic_error&) {}
    try {
        PT::integrals(hf,ci,gamma,{},true,bytes-1);
        throw std::runtime_error("PT2 selective transform ignored its workspace limit");
    } catch (const std::length_error&) {}
    try {
        PT::integrals(hf,parent,zero,{},false,budget-1);
        throw std::runtime_error("PT2 transform ignored its workspace limit");
    } catch (const std::length_error&) {}
}
