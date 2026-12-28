#pragma once

#include "Basis.h"
#include "NOCIKernel.h"
#include "RestrictedHartreeFock.h"
#include "SpinProjectedTransitionTests.h"

#include <Eigen/Cholesky>
#include <array>
#include <cmath>
#include <stdexcept>

namespace NOCIReference {
    using SpinProjectionReference::State;

    // In the orthonormal Fock space, b_mu = sum_i X(mu,i) a_i allows
    // direct contraction with the original AO operators. Retain the states
    // b_p |psi> and b_r b_p |psi> for all eight spin orbitals.
    struct Removed {
        std::array<State, 8> one;
        std::array<std::array<State, 8>, 8> two;

        Removed(const State& psi, const Eigen::MatrixXd& X)
        {
            auto remove = [&](const State& ket, int p) {
                State hole = State::Zero(256);
                for (int i = 0; i < 4; ++i)
                    hole += X(p % 4, i) * SpinProjectionReference::act(ket, p / 4 * 4 + i, false);
                return hole;
            };
            for (int p = 0; p < 8; ++p) {
                one[p] = remove(psi, p);
                for (int r = 0; r < 8; ++r)
                    two[p][r] = remove(one[p], r);
            }
        }
    };
}

inline void checkNOCIKernels(const Chemistry::Basis& basis)
{
    using Eigen::MatrixXd;
    using namespace SpinProjectionReference;
    using HartreeFock::NOCIDetail::ComputePair;

    // Asymmetric H4 geometry to exercise nonzero elements along all axes.
    const auto* hydrogen = basis.FindAtomByZ(1);
    if (!hydrogen) throw std::runtime_error("Missing hydrogen basis for NOCI");
    Systems::Molecule mol;
    mol.atoms.assign(4, *hydrogen);
    mol.atoms[0].SetPosition({ 0., 0., 0. });
    mol.atoms[1].SetPosition({ 1.6, .2, -.3 });
    mol.atoms[2].SetPosition({ -.4, 2., .7 });
    mol.atoms[3].SetPosition({ .6, .4, 1.8 });
    mol.alphaElectrons = mol.betaElectrons = 2;
    mol.Init();
    HartreeFock::RestrictedHartreeFock hf;
    hf.Init(&mol);
    const auto& S = hf.GetOverlapMatrix().matrix;
    const auto& r = hf.GetMomentMatrix();
    const auto eri = hf.integralsRepository.GetSpatialIntegrals();
    const auto constant = mol.NuclearRepulsionEnergy();
    const MatrixXd I = MatrixXd::Identity(4, 4);
    if (S.rows() != 4) throw std::runtime_error("Expected four H4/STO-3G functions");
    const MatrixXd X = S.llt().matrixU().solve(I);
    auto ao = [&](const OccupiedDeterminant& d) -> OccupiedDeterminant {
        return { X * d.alpha, X * d.beta };
    };

    auto check = [&](const OccupiedDeterminant& left, const OccupiedDeterminant& right) {
        const double m = .5 * (left.alpha.cols() - left.beta.cols());
        const double electrons = static_cast<double>(left.alpha.cols() + left.beta.cols());
        const State g = project(expand(left), m, electrons / 2.);
        const State t = project(expand(right), m, electrons / 2.);
        const NOCIReference::Removed bra(g, X), ket(t, X);
        const double overlap = g.dot(t);
        double energy = constant * overlap;
        Vector3D<double> moment;
        // The Fock-space signs include exchange. The four-index integral
        // (ij|kl) multiplies <b_k b_i g | b_l b_j t> for each spin pair.
        for (int spin : { 0, 4 })
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j) {
                    const int p = spin + i, q = spin + j;
                    const double rho = bra.one[p].dot(ket.one[q]);
                    energy += hf.h(i, j) * rho;
                    moment -= Vector3D<double>(r.matrix(i, j), r.matrixY(i, j), r.matrixZ(i, j)) * rho;
                    for (int other : { 0, 4 })
                        for (int k = 0; k < 4; ++k)
                            for (int l = 0; l < 4; ++l)
                                energy += .5 * eri(i, j, k, l) * bra.two[p][other + k].dot(ket.two[q][other + l]);
                }

        const auto a = ao(left), b = ao(right);
        const auto forward = ComputePair(a, b, S, hf.h, r.matrix, r.matrixY, r.matrixZ, eri, constant);
        const auto reverse = ComputePair(b, a, S, hf.h, r.matrix, r.matrixY, r.matrixZ, eri, constant);
        for (const auto* pair : { &forward, &reverse })
            if (!(std::abs(pair->overlap - overlap) < 1.e-11 &&
                  std::abs(pair->hamiltonian - energy) < 1.e-10 &&
                  (pair->dipole - moment).Length() < 1.e-10))
                throw std::runtime_error("Spin-projected NOCI pair disagrees with explicit Fock-space matrix elements");

        // These are raw kernels, before orthogonalization or normalization.
        const auto shifted = ComputePair(a, b, S, hf.h, r.matrix + 3. * S, r.matrixY - 5. * S,
            r.matrixZ + 7. * S, eri, constant + 2.);
        if (!(std::abs(shifted.hamiltonian - energy - 2. * overlap) < 1.e-10 &&
              (shifted.dipole - moment + Vector3D<double>(3., -5., 7.) * (electrons * overlap)).Length() < 1.e-10))
            throw std::runtime_error("NOCI energy offset or dipole origin shift is inconsistent with overlap");
        return forward;
    };

    const MatrixXd a = I.leftCols(2), empty(4, 0);
    MatrixXd b(4, 2), c(4, 2);
    b.col(0) = .8 * I.col(0) + .6 * I.col(2);
    b.col(1) = .6 * I.col(1) - .8 * I.col(3);
    c.col(0) = .6 * I.col(0) - .8 * I.col(3);
    c.col(1) = .8 * I.col(1) + .6 * I.col(2);
    const auto determinant = ao({ a, a });
    bool invalid = false;
    try {
        ComputePair(determinant, determinant, S, I.topLeftCorner(3, 3),
            r.matrix, r.matrixY, r.matrixZ, eri, constant);
    } catch (const std::invalid_argument&) {
        invalid = true;
    }
    if (!invalid) throw std::runtime_error("NOCI accepted mismatched AO operators");
    check({ a, a }, { a, a });
    check({ a, b }, { a, b });
    check({ a, b }, { c, a });
    check({ a, b.leftCols(1) }, { c, a.leftCols(1) });
    check({ b.leftCols(1), a }, { a.leftCols(1), c });
    check({ empty, I.col(0) }, { empty, I.col(2) });
    check({ a, empty }, { c, empty });

    // Exactly one, two or four vanishing singular values. A double
    // substitution has a finite two-electron coupling despite zero overlap.
    check({ I.col(0), I.col(0) }, { I.col(2), I.col(0) });
    const auto pair = check({ I.col(0), I.col(0) }, { I.col(1), I.col(1) });
    const auto flipped = check({ I.col(0), I.col(0) }, { -I.col(1), I.col(1) });
    if (!(std::abs(pair.overlap) < 1.e-12 && pair.dipole.Length() < 1.e-12 &&
          pair.hamiltonian > 1.e-6 && std::abs(pair.hamiltonian + flipped.hamiltonian) < 1.e-11))
        throw std::runtime_error("Lost NOCI double-substitution coupling or determinant phase");
    check({ a, a }, { I.rightCols(2), I.rightCols(2) });
}
