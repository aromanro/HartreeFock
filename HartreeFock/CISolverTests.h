#pragma once

#include "CISolver.h"
#include <Eigen/Eigenvalues>
#include <limits>
#include <stdexcept>

inline void checkCISolver()
{
    using namespace HartreeFock::CI;
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    constexpr int n = 117;
    constexpr std::size_t budget = 1 << 20;
    MatrixXd h = VectorXd::LinSpaced(n, -1., 6.).asDiagonal();
    for (int i = 1; i < n; ++i) {
        h(i-1,i) = h(i,i-1) = -.07;
        if (i > 6) h(i-7,i) = h(i,i-7) = .03;
    }
    int calls = 0;
    auto action = [&](const VectorXd& x) -> VectorXd { ++calls; return h * x; };
    auto compare = [&](int k, int limit, const MatrixXd& guesses = MatrixXd()) {
        calls = 0;
        const auto result = davidson(action, h.diagonal(), k, 1.e-10, budget, limit, 200, guesses);
        const Eigen::SelfAdjointEigenSolver<MatrixXd> dense(h);
        if (dense.info() != Eigen::Success || result.products != calls ||
            result.energies.size() != k || (result.energies - dense.eigenvalues().head(k)).norm() > 1.e-9 ||
            !(result.vectors.transpose() * result.vectors).isIdentity(1.e-9) ||
            (h * result.vectors - result.vectors * result.energies.asDiagonal()).norm() > 1.e-9)
            throw std::runtime_error("CI Davidson disagrees with dense diagonalization");
        return result.restarts;
    };
    if (!compare(3, 10)) throw std::runtime_error("Expected a CI Davidson restart");

    // The two lowest eigenvalues are in a disconnected sector with high
    // diagonal entries. The supplied guesses all miss that sector.
    h.setIdentity();
    for (int i : { 77, 95 }) {
        h(i,i) = h(i+1,i+1) = 2.;
        h(i+1,i) = h(i,i+1) = -5.;
    }
    compare(2, 12, MatrixXd::Identity(n, 2));
    h(95,95) += 1.e-7;
    compare(2, 12);
    h = VectorXd::LinSpaced(n, -1., 6.).asDiagonal();
    compare(4, 14);

    calls = 0;
    try {
        davidson(action, h.diagonal(), 3, 1.e-10, davidsonWorkspace(n, 3, 6) - 1);
        throw std::runtime_error("CI Davidson exceeded its workspace");
    } catch (const std::length_error&) {}
    if (calls) throw std::runtime_error("CI Davidson budget checked after products");
    try {
        davidsonWorkspace((std::numeric_limits<Eigen::Index>::max)(), 2);
        throw std::runtime_error("CI Davidson accepted overflowing storage");
    } catch (const std::length_error&) {}
    auto reject = [&](const auto& operation) {
        try { operation(); }
        catch (const std::runtime_error&) { return; }
        throw std::runtime_error("CI Davidson accepted an invalid operator");
    };
    h(1,0) = 2.;
    reject([&] { davidson(action, h.diagonal(), 2, 1.e-10, budget); });
    reject([&] {
        davidson([](const VectorXd&) { return VectorXd::Zero(1); }, h.diagonal(), 2, 1.e-10, budget);
    });
}
