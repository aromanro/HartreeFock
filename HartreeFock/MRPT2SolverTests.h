#pragma once

#include "MRPT2Solver.h"

#include <cmath>

inline void TestMRPT2Solver()
{
    using namespace HartreeFock;
    using Eigen::VectorXd;
    using Eigen::MatrixXd;
    auto require = [](bool ok, const char* message) {
        if (!ok) throw std::runtime_error(message);
    };
    auto refuses = [](auto&& run) {
        try { run(); } catch (const std::runtime_error&) { return; }
        throw std::runtime_error("PT2 solver unexpectedly accepted a failed solve");
    };

    // Section 7.3 in its two physical directions after metric reduction.
    MatrixXd D(2,2);
    D << 2., .5, .5, 1.;
    VectorXd v(2);
    v << .3, -.2;
    const auto action = [&](const VectorXd& x) -> VectorXd { return D * x; };
    const double projected[] = {-.131428571429, -.107112970711, -.124508997899};
    const double hylleraas[] = {-.131428571429, -.126709966562, -.131022322198};
    for (auto backend : {PTBackend::Reference, PTBackend::Streamed}) {
        MRPT2State out;
        out.backend = backend;
        MRPT2Options opts;
        opts.method = MRPT2Method::SingleStateCASPT2;
        int j = 0;
        for (auto shift : {ShiftKind::None, ShiftKind::Real, ShiftKind::SpectralImaginary}) {
            opts.shift = shift;
            opts.shiftHartree = shift == ShiftKind::None ? 0. : .2;
            const auto t = PT::solve(action,v,opts,out,nullptr);
            require(std::abs(*out.projectedHartree - projected[j]) < 1.e-12 &&
                std::abs(*out.hylleraasHartree - hylleraas[j]) < 1.e-12 &&
                out.correctionHartree == *out.hylleraasHartree && out.residual < 1.e-12 &&
                std::abs(out.referenceWeight * (1. + t.squaredNorm()) - 1.) < 1.e-12 &&
                std::abs(out.largestAmplitude - t.cwiseAbs().maxCoeff()) < 1.e-12,
                "PT2 energy estimators, residual or reference weight");
            if (j == 0)
                require((t - Eigen::Vector2d(-8./35.,11./35.)).norm() < 1.e-12,
                    "Unshifted PT2 physical amplitudes");
            if (backend == PTBackend::Streamed)
                require(out.iterations > 0 && !out.closestDenominator && !out.closestCoupling,
                    "Matrix-free PT2 should not claim exact spectral diagnostics");
            else require(out.closestDenominator && out.closestCoupling &&
                std::abs(*out.closestDenominator - (1.5 - std::sqrt(.5))) < 1.e-12,
                "Incorrect PT2 closest eigenvalue");
            ++j;
        }

        // Indefinite and singular equations. A positive real shift moves
        // the driven pole to -s, while the spectral imaginary shift stays finite.
        for (double gap : {-.3, -.2, -1.e-5, 0., 1.e-5, .1}) {
            auto diagonal = [gap](const VectorXd& x) -> VectorXd {
                return Eigen::Vector2d(gap * x[0],x[1]);
            };
            for (auto shift : {ShiftKind::None, ShiftKind::Real, ShiftKind::SpectralImaginary}) {
                opts.shift = shift;
                opts.shiftHartree = shift == ShiftKind::None ? 0. : .2;
                auto run = [&] { return PT::solve(diagonal,v,opts,out,nullptr); };
                const double d = shift == ShiftKind::Real ? gap + .2 : gap;
                if (d == 0. && shift != ShiftKind::SpectralImaginary) {
                    refuses(run);
                    continue;
                }
                const auto t = run();
                const double expected = shift == ShiftKind::SpectralImaginary ?
                    -.3 * gap / (gap * gap + .04) : -.3 / d;
                require(std::abs(t[0] - expected) < 1.e-8 * (1. + std::abs(expected)) &&
                    out.residual < 1.e-9, "PT2 denominator sweep");
                if (shift == ShiftKind::SpectralImaginary)
                    require((diagonal(diagonal(t) + v) + .04 * t).norm() < 1.e-10,
                        "Incorrect spectral imaginary-shift equation");
                if (backend == PTBackend::Reference)
                    require(std::abs(*out.closestDenominator - gap) < 1.e-12 &&
                        std::abs(*out.closestCoupling - .3) < 1.e-12 &&
                        (std::abs(gap) > 1.e-4 || out.intruder), "PT2 pole diagnostics");
            }
        }
        opts.shift = ShiftKind::None;
        opts.shiftHartree = 0.;
        auto singular = [](const VectorXd& x) -> VectorXd { return Eigen::Vector2d(0.,x[1]); };
        const auto dark = PT::solve(singular,Eigen::Vector2d(0.,.2),opts,out,nullptr);
        require((dark - Eigen::Vector2d(0.,-.2)).norm() < 1.e-12 &&
            (backend == PTBackend::Streamed || (out.intruder && *out.closestCoupling == 0.)),
            "PT2 undriven null direction");

        opts.maxIterations = 1;
        if (backend == PTBackend::Streamed)
            refuses([&] { PT::solve(action,v,opts,out,nullptr); });
        std::atomic_bool stop{false};
        refuses([&] {
            PT::solve([&](const VectorXd& x) { stop = true; return action(x); },v,opts,out,&stop);
        });
        opts.workspaceBytes = PT::solverBytes(2,backend) - 1;
        try {
            PT::solve(action,v,opts,out,nullptr);
            throw std::runtime_error("PT2 solver ignored the workspace limit");
        } catch (const std::length_error&) {}
    }

    // Exercise many Lanczos steps on a coupled indefinite operator with
    // both signs of the spectrum. Compare vectors as well as energies.
    constexpr int n = 48;
    MatrixXd A = MatrixXd::Zero(n,n);
    VectorXd source(n);
    for (int i = 0; i < n; ++i) {
        A(i,i) = (i%2 ? -1. : 1.) * (.25 + .025*i);
        if (i) A(i,i-1) = A(i-1,i) = -.07;
        source[i] = .01 * std::sin(i+1.);
    }
    const auto coupled = [&](const VectorXd& x) -> VectorXd { return A * x; };
    for (auto shift : {ShiftKind::None, ShiftKind::Real, ShiftKind::SpectralImaginary}) {
        MRPT2Options opts;
        opts.shift = shift;
        opts.shiftHartree = shift == ShiftKind::None ? 0. : .15;
        MRPT2State ref, streamed;
        ref.backend = PTBackend::Reference;
        streamed.backend = PTBackend::Streamed;
        const auto exact = PT::solve(coupled,source,opts,ref,nullptr);
        const auto x = PT::solve(coupled,source,opts,streamed,nullptr);
        require((x-exact).norm() < 1.e-9 && streamed.iterations > 3 &&
            std::abs(ref.correctionHartree-streamed.correctionHartree) < 1.e-10 &&
            PT::solverBytes(n,streamed.backend) < PT::solverBytes(n,ref.backend),
            "Matrix-free PT2 disagrees with dense indefinite solution");
    }
}
