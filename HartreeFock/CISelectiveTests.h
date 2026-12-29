#pragma once

#include "CIDetail.h"
#include "CISelective.h"
#include "RestrictedHartreeFock.h"
#include <Eigen/Cholesky>
#include <cmath>
#include <limits>
#include <stdexcept>

inline void checkCISelective(const Chemistry::Basis& basis)
{
    using namespace HartreeFock;
    using namespace HartreeFock::CI;
    if (!basis.Supports(8, 1)) throw std::runtime_error("Missing water basis for selective CI");
    Systems::Molecule molecule;
    molecule.atoms = { *basis.FindAtomByZ(8), *basis.FindAtomByZ(1), *basis.FindAtomByZ(1) };
    molecule.atoms[0].SetPosition({ 0., 0., 0. });
    molecule.atoms[1].SetPosition({ 1.65, 1.18, -.35 });
    molecule.atoms[2].SetPosition({ -1.60, 1.09, .16 });
    molecule.alphaElectrons = molecule.betaElectrons = 5;
    molecule.Init();
    RestrictedHartreeFock hf;
    hf.Init(&molecule);
    if (hf.numberOfOrbitals != 7) throw std::runtime_error("Expected STO-3G water for selective CI");
    const MatrixXd C = hf.GetOverlapMatrix().matrix.llt().matrixU().solve(MatrixXd::Identity(7, 7));
    const ActiveSpace core{ { 5, 0, 3 }, { 6, 2, 1 }, { 4 }, 2, 2 };
    const ActiveSpace valence{ {}, { 6, 2, 1, 0, 5, 3 }, { 4 }, 5, 5 };
    for (const auto& space : { core, valence, allActive(7, 5, 5) }) {
        const auto limit = selectiveWorkspace(7, static_cast<int>(space.active.size()));
        const auto a = transform(hf, C, space, 1 << 20);
        const auto b = selective(hf, C, space, limit);
        if (!(std::abs(a.core - b.core) < 1.e-10 &&
            (a.h - b.h).cwiseAbs().maxCoeff() < 1.e-11 &&
            (a.eri - b.eri).cwiseAbs().maxCoeff() < 1.e-11 &&
            b.eri == b.eri.transpose()))
            throw std::runtime_error("Selective CI differs from the full MO transformation");
        try {
            selective(hf, C, space, limit - 1);
            throw std::runtime_error("Selective CI ignored its memory budget");
        } catch (const std::length_error&) {}
    }

    // Independent full-MO contraction. Use nonsymmetric two-body entries to
    // detect packed-pair shortcuts that assume a symmetric density tensor.
    CIDensity d;
    d.one.resize(3,3);
    d.one << 1.8, .03, -.25, .03, .4, .1, -.25, .1, 1.8;
    d.pair.resize(9,9);
    for (int p = 0; p < 9; ++p)
        for (int q = 0; q < 9; ++q)
            d.pair(p,q) = .2 * std::sin(7.*p + 3.*q);
    const MatrixXd h = C.transpose() * hf.h * C;
    const auto eri = hf.integralsRepository.TransformSpatialIntegrals(C);
    const auto& a = core.active;
    MatrixXd expected = MatrixXd::Zero(7,7);
    for (int t = 0; t < 7; ++t) {
        auto fc = [&](int p) {
            double f = h(t,p);
            for (int i : core.inactive) f += 2. * eri(t,p,i,i) - eri(t,i,i,p);
            return f;
        };
        for (int i : core.inactive) {
            expected(t,i) = 2. * fc(i);
            for (int u = 0; u < 3; ++u)
                for (int v = 0; v < 3; ++v)
                    expected(t,i) += d.one(u,v) * (2.*eri(t,i,a[u],a[v]) - eri(t,a[u],i,a[v]));
        }
        for (int u = 0; u < 3; ++u)
            for (int v = 0; v < 3; ++v) {
                expected(t,a[u]) += d.one(u,v) * fc(a[v]);
                for (int w = 0; w < 3; ++w)
                    for (int x = 0; x < 3; ++x)
                        expected(t,a[u]) += d.pair(u*3+v,w*3+x) * eri(t,a[v],a[w],a[x]);
            }
    }
    const auto fockBytes = selectiveFockWorkspace(7,3);
    const MatrixXd G = selectiveFock(hf, C, core, d, fockBytes);
    if (!((G - expected).cwiseAbs().maxCoeff() < 1.e-10))
        throw std::runtime_error("Selective generalized Fock differs from full MO contractions");
    try {
        selectiveFock(hf, C, core, d, fockBytes - 1);
        throw std::runtime_error("Selective generalized Fock ignored its memory budget");
    } catch (const std::length_error&) {}

    try {
        selectiveWorkspace((std::numeric_limits<int>::max)(), 2);
        throw std::runtime_error("Selective CI missed integral count overflow");
    } catch (const std::length_error&) {}
    hf.terminate = true;
    try { selective(hf, C, core, 1 << 20); }
    catch (const std::runtime_error&) { return; }
    throw std::runtime_error("Selective CI ignored cancellation");
}
