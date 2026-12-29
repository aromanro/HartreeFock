#include "MRPT2Solver.h"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <limits>

namespace HartreeFock::PT {
    using Eigen::Index;
    using Eigen::MatrixXd;
    using Eigen::VectorXd;

    std::size_t solverBytes(Index rank, PTBackend backend)
    {
        if (rank < 0) throw std::invalid_argument("Negative PT2 retained rank");
        const double n = static_cast<double>(rank);
        // Includes shifted right hand side, doubled imaginary system,
        // Krylov directions, residuals and eigensolver work. The action
        // itself owns its workspace and is accounted for by the caller.
        const double elements = 36. * n + (backend == PTBackend::Streamed ? 0. : 8. * n * n);
        return CI::checkedBytes(elements * sizeof(double), (std::numeric_limits<std::size_t>::max)());
    }

    namespace {
        constexpr double poleTolerance = 1.e-12;
        constexpr double gapWarning = 1.e-3;

        // Symmetric Lanczos MINRES. A tridiagonal column needs just the
        // previous two Givens rotations and two solution directions. This
        // also handles negative eigenvalues and negative real-shifted gaps.
        VectorXd minres(const Action& apply, const VectorXd& rhs, double target,
            int maxIterations, MRPT2State& out, CI::Stop stop)
        {
            const Index n = rhs.size();
            VectorXd x = VectorXd::Zero(n);
            double remainder = rhs.norm();
            if (remainder == 0.) return x;
            VectorXd v = rhs / remainder, previous = x, direction = x, older = x;
            double c1 = 1., s1 = 0., c2 = 1., s2 = 0., beta = 0.;
            while (out.iterations < maxIterations) {
                CI::check(stop);
                ++out.iterations;
                VectorXd next = apply(v);
                next -= beta * previous;
                const double alpha = v.dot(next);
                next -= alpha * v;
                const double epsilon = s2 * beta;
                const double delta = c1 * c2 * beta + s1 * alpha;
                const double last = c1 * alpha - s1 * c2 * beta;
                beta = next.norm();
                const double pivot = std::hypot(last,beta);
                if (!(pivot > poleTolerance) || !std::isfinite(pivot))
                    throw std::runtime_error("PT2 MINRES encountered a singular driven mode");
                const double c = last / pivot, s = beta / pivot;
                older = ((v - delta * direction - epsilon * older) / pivot).eval();
                direction.swap(older);
                x += (c * remainder) * direction;
                remainder *= -s;

                if (std::abs(remainder) <= target || beta <= poleTolerance) {
                    // Loss of orthogonality can make the projected residual
                    // optimistic. Restart only if the physical residual needs it.
                    VectorXd residual = rhs - apply(x);
                    remainder = residual.norm();
                    if (remainder <= target) return x;
                    if (beta <= poleTolerance)
                        throw std::runtime_error("PT2 driven pole or inconsistent linear system");
                    previous.setZero();
                    direction.setZero();
                    older.setZero();
                    v = residual / remainder;
                    c1 = c2 = 1.;
                    s1 = s2 = beta = 0.;
                    continue;
                }
                previous.swap(v);
                v = next / beta;
                c2 = c1; s2 = s1;
                c1 = c; s1 = s;
            }
            throw std::runtime_error("PT2 MINRES failed to converge within the iteration limit");
        }

        VectorXd spectral(const Action& apply, const VectorXd& b,
            double real, double eta, MRPT2State& out, CI::Stop stop)
        {
            const Index n = b.size();
            MatrixXd A(n,n);
            for (Index j = 0; j < n; ++j) {
                CI::check(stop);
                A.col(j) = apply(VectorXd::Unit(n,j));
            }
            if ((A - A.transpose()).norm() > 1.e-10 * (std::max)(1.,A.norm()))
                throw std::runtime_error("PT2 retained operator is not symmetric");
            Eigen::SelfAdjointEigenSolver<MatrixXd> eig(.5 * (A + A.transpose()));
            CI::check(stop);
            if (eig.info() != Eigen::Success)
                throw std::runtime_error("PT2 retained operator diagonalization failed");
            const auto& V = eig.eigenvectors();
            const auto& gaps = eig.eigenvalues();
            const VectorXd g = V.transpose() * b;
            VectorXd y(n), imag(n);
            const double roundoff = 64. * std::numeric_limits<double>::epsilon() * b.norm();
            for (Index j = 0; j < n; ++j) {
                const double gap = gaps[j], d = gap + real;
                if (!out.closestDenominator || std::abs(gap) < std::abs(*out.closestDenominator)) {
                    out.closestDenominator = gap;
                    out.closestCoupling = std::abs(g[j]);
                }
                if (std::abs(gap) < gapWarning || std::abs(d) < gapWarning)
                    out.intruder = true;
                if (eta != 0.) {
                    const double scale = std::hypot(d,eta);
                    y[j] = -(d / scale) * (g[j] / scale);
                    imag[j] = (eta / scale) * (g[j] / scale);
                } else if (std::abs(d) <= poleTolerance) {
                    if (std::abs(g[j]) > roundoff)
                        throw std::runtime_error("PT2 driving term at a singular denominator");
                    y[j] = 0.; // undriven null direction, minimum-norm convention
                } else y[j] = -g[j] / d;
            }
            VectorXd x(eta == 0. ? n : 2*n);
            x.head(n).noalias() = V * y;
            if (eta != 0.) x.tail(n).noalias() = V * imag;
            return x;
        }
    }

    VectorXd solve(const Action& action, const VectorXd& b, const MRPT2Options& o,
        MRPT2State& out, CI::Stop stop)
    {
        CI::check(stop);
        const Index n = b.size();
        if (!b.allFinite() || !(o.linearTolerance > 0.) || !std::isfinite(o.linearTolerance) ||
            o.maxIterations < 1 || !(o.shiftHartree >= 0.) || !std::isfinite(o.shiftHartree) ||
            (o.shift == ShiftKind::None) != (o.shiftHartree == 0.) ||
            (o.shift != ShiftKind::None && o.shift != ShiftKind::Real &&
                o.shift != ShiftKind::SpectralImaginary))
            throw std::invalid_argument("Invalid PT2 solver inputs");
        if (solverBytes(n,out.backend) > (o.workspaceBytes ? o.workspaceBytes : CIWorkspaceLimit({})))
            throw std::length_error("PT2 solve exceeds workspace budget");
        out.iterations = 0;
        out.intruder = false;
        out.closestDenominator.reset();
        out.closestCoupling.reset();
        out.shift = o.shift;
        out.shiftHartree = o.shiftHartree;
        const double real = o.shift == ShiftKind::Real ? o.shiftHartree : 0.;
        const double eta = o.shift == ShiftKind::SpectralImaginary ? o.shiftHartree : 0.;
        const double target = o.linearTolerance * b.norm();
        const auto apply = [&](const VectorXd& x) -> VectorXd {
            CI::check(stop);
            if (n == 0) return {};
            VectorXd y = action(x);
            CI::check(stop);
            if (y.size() != n || !y.allFinite())
                throw std::runtime_error("Invalid PT2 matrix action");
            return y;
        };

        // For an imaginary shift solve the real symmetric system
        // [ A  -eta I; -eta I  -A ] [t;u] = [-b;0]. Its first block t is
        // exactly -A (A^2 + eta^2 I)^-1 b without squaring the condition number.
        const auto shifted = [&](const VectorXd& x) -> VectorXd {
            if (eta == 0.) return apply(x) + real * x;
            VectorXd y(2*n);
            y.head(n) = apply(x.head(n)) - eta * x.tail(n);
            y.tail(n) = -apply(x.tail(n)) - eta * x.head(n);
            return y;
        };
        VectorXd rhs = VectorXd::Zero(eta == 0. ? n : 2*n);
        rhs.head(n) = -b;
        VectorXd x;
        if (n == 0) x = rhs;
        else if (out.backend == PTBackend::Streamed)
            x = minres(shifted,rhs,target,o.maxIterations,out,stop);
        else x = spectral(apply,b,real,eta,out,stop);

        out.residual = (shifted(x) - rhs).norm();
        if (!x.allFinite() || !(out.residual <= target))
            throw std::runtime_error("PT2 shifted equation residual exceeds tolerance");
        const VectorXd t = x.head(n);
        out.largestAmplitude = n ? t.cwiseAbs().maxCoeff() : 0.;
        out.firstOrderNormSquared = t.squaredNorm();
        out.referenceWeight = 1. / (1. + out.firstOrderNormSquared);
        out.projectedHartree = b.dot(t);
        out.hylleraasHartree = 2. * *out.projectedHartree + t.dot(apply(t));
        out.correctionHartree = *out.hylleraasHartree;
        if (!std::isfinite(out.firstOrderNormSquared) || !std::isfinite(out.correctionHartree))
            throw std::runtime_error("Non-finite PT2 solution");
        // A matrix-free solve cannot certify the closest eigenvalue. Report
        // amplitude and response warnings without inventing a spectral gap.
        if (out.referenceWeight < .9 || gapWarning * x.norm() > b.norm())
            out.intruder = true;
        return t;
    }
}
