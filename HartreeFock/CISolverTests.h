#pragma once

#include "CISolver.h"
#include "CISRoots.h"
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
    // An exact one-dimensional subspace has a zero residual immediately.
    // When requested, energy convergence still needs a second projection.
    auto identity = [](const VectorXd& x) { return x; };
    reject([&] { davidson(identity, VectorXd::Ones(1), 1, 1.e-11, budget, 0, 1, {}, 1.e-10); });
    davidson(identity, VectorXd::Ones(1), 1, 1.e-11, budget, 0, 2, {}, 1.e-10);

    // A cutoff on the eighth root must grow the initial block to discover
    // the ninth (degenerate) root. No full matrix may be requested here.
    using HartreeFock::CISRoots;
    using Spectral::CISAlgorithm;
    const auto forbidden = []() -> MatrixXd {
        throw std::logic_error("Partial CIS solve attempted dense construction");
    };
    VectorXd diag = VectorXd::LinSpaced(160, 1., 160.);
    diag[8] = diag[7];
    auto apply = [&](const VectorXd& x) -> VectorXd { return diag.cwiseProduct(x); };
    const CISRoots partial(CISRoots::Channel::Singlet, {0, 8.*Hartree, CISAlgorithm::Davidson}, diag.size(),
        forbidden, [&] { return diag; }, apply);
    if (partial.algorithm != CISAlgorithm::Davidson || partial.eigenvalues().size() <= 9 ||
        partial.eigenvalues().size() >= diag.size() ||
        !partial.eigenvalues().head(10).isApprox(diag.head(10), 1.e-10))
        throw std::runtime_error("CIS cutoff search missed the end of a degenerate cluster");
    // At this dimension Automatic should go directly to dense, even when
    // the initial energy search would have requested just eight roots.
    const CISRoots automatic(CISRoots::Channel::Singlet, {0, 8.*Hartree}, diag.size(),
        [&]() -> MatrixXd { return diag.asDiagonal(); },
        []() -> VectorXd { throw std::runtime_error("Unexpected automatic CIS iteration"); }, apply);
    if (automatic.algorithm != CISAlgorithm::Dense || !automatic.eigenvalues().isApprox(diag, 1.e-10))
        throw std::runtime_error("Automatic CIS did not select dense for a small cutoff search");

    // The highest root determines whether a very small UCIS mode counts.
    // Also check rejection of a real instability and mid-product cancellation.
    diag[0] = 4.e-11;
    const Spectral::ExcitationLimits first{1, 0., CISAlgorithm::Davidson};
    const CISRoots skipped(CISRoots::Channel::Unrestricted, first, diag.size(),
        forbidden, [&] { return diag; }, apply);
    if (skipped.first != 1 || skipped.eigenvalues().size() != 2)
        throw std::runtime_error("Incorrect UCIS zero-mode scaling");
    std::atomic_bool cancelled{false};
    int elements = 0;
    auto element = [&](Eigen::Index i, Eigen::Index j) {
        if (++elements == diag.size() + 1) cancelled = true;
        return i == j ? diag[i] : 0.;
    };
    const HartreeFock::CISOperator<decltype(element)> op{diag.size(), cancelled, element};
    reject([&] { op.solve(CISRoots::Channel::Singlet, {2, 0., CISAlgorithm::Davidson}); });
    if (!cancelled || elements >= diag.size()*3)
        throw std::runtime_error("CIS ignored cancellation inside a sigma product");
    cancelled = false;
    auto cancelAtEnd = [&](Eigen::Index, Eigen::Index) { cancelled = true; return 1.; };
    const HartreeFock::CISOperator<decltype(cancelAtEnd)> lastRow{1, cancelled, cancelAtEnd};
    reject([&] { lastRow.solve(CISRoots::Channel::Singlet, {1}); });
    if (!cancelled) throw std::runtime_error("Expected a final-row cancellation in dense CIS");
    diag[0] = -.1;
    for (auto channel : { CISRoots::Channel::Singlet, CISRoots::Channel::Unrestricted })
        reject([&] { CISRoots(channel, first, diag.size(), forbidden, [&] { return diag; }, apply); });
}
