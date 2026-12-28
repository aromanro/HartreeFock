#pragma once

#include "SpinProjectedTransition.h"
#include <bitset>
#include <cmath>
#include <stdexcept>

namespace SpinProjectionReference {
    // Explicit Fock space of four spatial orbitals, alpha before beta. This
    // reference uses only creation/annihilation operators and a polynomial in S^2.
    using State = Eigen::VectorXd;
    using HartreeFock::OccupiedDeterminant;

    inline State act(const State& ket, int orbital, bool create)
    {
        State result = State::Zero(256);
        const unsigned bit = 1u << orbital;
        for (unsigned i = 0; i < 256; ++i) {
            if (ket(i) == 0. || bool(i & bit) == create) continue;
            const auto below = std::bitset<8>(i & (bit - 1)).count();
            result(i ^ bit) = (below % 2 ? -1. : 1.) * ket(i);
        }
        return result;
    }

    inline State expand(const OccupiedDeterminant& det)
    {
        State ket = State::Zero(256);
        ket(0) = 1.;
        for (int offset : { 4, 0 }) {
            const auto& occupied = offset ? det.beta : det.alpha;
            for (Eigen::Index j = occupied.cols(); j-- > 0;) {
                State next = State::Zero(256);
                for (int i = 0; i < 4; ++i)
                    next += occupied(i, j) * act(ket, offset + i, true);
                ket.swap(next);
            }
        }
        return ket;
    }

    inline State spinFlip(const State& ket, bool raise)
    {
        State result = State::Zero(256);
        for (int i = 0; i < 4; ++i)
            result += act(act(ket, i + (raise ? 4 : 0), false), i + (raise ? 0 : 4), true);
        return result;
    }

    inline State project(State ket, double m, double maxSpin)
    {
        // S^2 = S- S+ + M(M+1). Remove each spin above |M| in turn.
        const double s = std::abs(m);
        for (double j = s + 1.; j <= maxSpin; ++j) {
            const State s2 = spinFlip(spinFlip(ket, true), false) + (m * (m + 1.)) * ket;
            ket = (j * (j + 1.) * ket - s2) / (j * (j + 1.) - s * (s + 1.));
        }
        return ket;
    }

    inline double dipole(const State& ground, const State& target, const Eigen::MatrixXd& r)
    {
        double result = 0.;
        for (int offset : { 0, 4 })
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    if (r(i, j) != 0.)
                        result -= r(i, j) * act(ground, i + offset, false).dot(act(target, j + offset, false));
        return result;
    }
}

inline void checkSpinProjectedTransitions()
{
    using Eigen::MatrixXd;
    using HartreeFock::ComputeSpinProjectedTransitionDipole;
    using namespace SpinProjectionReference;

    const MatrixXd I = MatrixXd::Identity(4, 4);
    MatrixXd x = MatrixXd::Zero(4, 4), y = x, z = x;
    x(0, 2) = x(2, 0) = 1.;
    y(1, 2) = y(2, 1) = 1.;
    z(0, 0) = 1.;
    z(3, 3) = -1.;

    auto check = [&](const OccupiedDeterminant& ground, const OccupiedDeterminant& target,
                     const OccupiedDeterminant* partner = nullptr) {
        const double m = .5 * (ground.alpha.cols() - ground.beta.cols());
        const double maxSpin = .5 * (ground.alpha.cols() + ground.beta.cols());
        State g = project(expand(ground), m, maxSpin);
        State t = project(expand(target), m, maxSpin);
        const double wg = g.squaredNorm(), wt = t.squaredNorm();
        double partnerOverlap = 0.;
        if (partner) {
            const State p = project(expand(*partner), m, maxSpin);
            partnerOverlap = p.dot(t) / std::sqrt(wt * p.squaredNorm());
            t += (partnerOverlap < 0. ? -1. : 1.) * p;
        }
        g.normalize();
        t.normalize();
        const double overlap = g.dot(t);
        t -= overlap * g;
        t.normalize();
        const Vector3D<double> expected(dipole(g, t, x), dipole(g, t, y), dipole(g, t, z));
        auto verify = [&](const HartreeFock::SpinProjectedTransition& actual) {
            const auto& info = actual.info;
            if (!(info.spin == std::abs(m) && std::abs(info.groundWeight - wg) < 1.e-11 &&
                  std::abs(info.targetWeight - wt) < 1.e-11))
                throw std::runtime_error("Incorrect spin projection weights");
            if (!(info.partnerOverlap.has_value() == (partner != nullptr) &&
                  (!partner || std::abs(*info.partnerOverlap - partnerOverlap) < 1.e-11)))
                throw std::runtime_error("Incorrect projected determinant partner overlap");
            if (!(std::abs(info.overlap - overlap) < 1.e-11))
                throw std::runtime_error("Incorrect projected ground and target overlap");
            if (!((actual.dipole - expected).Length() < 1.e-11))
                throw std::runtime_error("Spin-projected dipole disagrees with explicit determinant expansion");
        };
        verify(ComputeSpinProjectedTransitionDipole(ground, target, I, x, y, z, partner));

        // The same orbitals in a nonorthogonal AO basis at a displaced origin.
        MatrixXd shear = MatrixXd::Zero(4, 4);
        shear(0, 2) = .3;
        shear(1, 3) = -.2;
        const MatrixXd basis = I + shear, inverse = I - shear;
        const MatrixXd S = basis.transpose() * basis;
        auto transform = [&](const OccupiedDeterminant& d) -> OccupiedDeterminant {
            return { inverse * d.alpha, inverse * d.beta };
        };
        const auto other = partner ? transform(*partner) : OccupiedDeterminant{};
        verify(ComputeSpinProjectedTransitionDipole(transform(ground), transform(target), S,
            basis.transpose() * x * basis + 9. * S, basis.transpose() * y * basis - 4. * S,
            basis.transpose() * z * basis + 2. * S, partner ? &other : nullptr));
    };

    // Both determinants contain quintet contamination. Symmetrizing a single
    // spin-reversed pair alone would leave this component in the singlet.
    const MatrixXd a = I.leftCols(2);
    MatrixXd b(4, 2), c(4, 2), d(4, 2);
    b.col(0) = .8 * I.col(0) + .6 * I.col(2);
    b.col(1) = .6 * I.col(1) + .8 * I.col(3);
    c.col(0) = .6 * I.col(0) - .8 * I.col(3);
    c.col(1) = .8 * I.col(1) + .6 * I.col(2);
    d.col(0) = .8 * I.col(0) - .6 * I.col(2);
    d.col(1) = (12. * I.col(1) - 5. * I.col(3)) / 13.;
    check({ a, b }, { c, d });
    check({ a, b.leftCols(1) }, { c, d.leftCols(1) });
    check({ b.leftCols(1), a }, { d.leftCols(1), c });
    const OccupiedDeterminant doubletPartner{ d, c.leftCols(1) };
    check({ a, b.leftCols(1) }, { c, d.leftCols(1) }, &doubletPartner);

    // An exact partner and a distinct partner. The second partner has zero
    // raw overlap with the target and negative overlap after spin projection.
    OccupiedDeterminant partner{ d, c };
    check({ a, b }, { c, d }, &partner);
    partner = { a, a };
    partner.alpha.col(1) = I.col(3);
    check({ a, b }, { c, d }, &partner);
    partner.beta.col(0).swap(partner.beta.col(1));
    check({ a, b }, { c, d }, &partner);
    c.col(0).swap(c.col(1));
    check({ a, b }, { c, d });

    // Single substitutions with vanishing overlap and a fully polarized case.
    check({ I.col(0), I.col(0) }, { I.col(2), I.col(0) });
    check({ a, MatrixXd(4, 0) }, { I.middleCols(1, 2), MatrixXd(4, 0) });

    // Nine singly occupied spatial orbitals with M=3/2. Of C(9,3) spin
    // assignments, C(9,3)-C(9,2) independent quartets have this M. By
    // permutation symmetry every assignment has quartet weight 4/7.
    const MatrixXd nine = MatrixXd::Identity(9, 9);
    const auto quartet = ComputeSpinProjectedTransitionDipole(
        { nine.leftCols(6), nine.leftCols(3) }, { nine.leftCols(6), nine.rightCols(3) },
        nine, nine, nine, nine);
    if (!(quartet.info.spin == 1.5 && std::abs(quartet.info.groundWeight - 1.) < 1.e-11 &&
          std::abs(quartet.info.targetWeight - 4. / 7.) < 1.e-11 && quartet.dipole.Length() < 1.e-11))
        throw std::runtime_error("Incorrect spin projection for a nine-electron quartet");

    auto rejected = [](auto&& calculate) {
        try { calculate(); }
        catch (const std::invalid_argument&) { return; }
        catch (const std::runtime_error&) { return; }
        throw std::runtime_error("Invalid spin-projected transition was accepted");
    };
    // Distinct raw determinants become the same singlet after projection.
    rejected([&] { ComputeSpinProjectedTransitionDipole({ a, b }, { b, a }, I, x, y, z); });
    rejected([&] { ComputeSpinProjectedTransitionDipole({ a, b }, { a, d.col(0) }, I, x, y, z); });
    rejected([&] { ComputeSpinProjectedTransitionDipole({ a, b }, { 2. * c, d }, I, x, y, z); });
    const OccupiedDeterminant unrelated{ I.col(3), I.col(3) };
    rejected([&] { ComputeSpinProjectedTransitionDipole({ I.col(0), I.col(0) },
        { I.col(2), I.col(0) }, I, x, y, z, &unrelated); });
    const std::atomic_bool cancelled{ true };
    rejected([&] { ComputeSpinProjectedTransitionDipole({ a, b }, { c, d }, I, x, y, z, nullptr, &cancelled); });
}
