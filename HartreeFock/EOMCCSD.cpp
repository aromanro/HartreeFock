#include "EOMCCSD.h"
#include "EOMCISGuess.h"
#include "ElectronicSolverPolicy.h"
#include "EOMDavidson.h"
#include "EOMTriples.h"
#include "CI.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"

#include <Eigen/Eigenvalues>
#include <Eigen/SparseCore>
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>

namespace HartreeFock {
    CI::Eigenstates EOM::cisGuesses(const Space& s, int roots, Spectral::CISAlgorithm algorithm)
    {
        using Eigen::VectorXd;
        using Eigen::MatrixXd;
        s.check();
        Spectral::ExcitationLimits{roots, 0., algorithm}.validate();
        const int n = s.restricted ? s.singles / 2 : s.singles;
        const int k = (std::min)(roots, n);
        if (!k) return {};

        // RHF uses the same interleaved spin pairs and column order as
        // Sector::q below. Symmetry gives (aa + ab + ba + bb)/2 = aa + ab.
        // UHF retains all spin-conserving singles in their packed order.
        std::vector<std::pair<int,int>> pairs;
        if (s.restricted)
            for (int i = 0; i < s.o; i += 2)
                for (int a = 0; a < s.v; a += 2)
                    pairs.emplace_back(s.single(i,a)-1, s.single(i+1,a+1)-1);
        auto interaction = [&](int row, int col) {
            const auto& x = s.states[row];
            const auto& y = s.states[col];
            return s.g(s.o + x.a, y.i, x.i, s.o + y.a);
        };
        auto element = [&](int row, int col) {
            const int i = s.restricted ? pairs[row].first : row;
            const int j = s.restricted ? pairs[col].first : col;
            double value = interaction(i, j);
            if (s.restricted) value += interaction(i, pairs[col].second);
            if (row == col) value += s.gaps[i];
            return value;
        };
        const auto block = s.restricted ? ElectronicBlock::RestrictedSeed : ElectronicBlock::UnrestrictedSeed;
        if (k < n && (algorithm == Spectral::CISAlgorithm::Davidson ||
            (algorithm == Spectral::CISAlgorithm::Automatic && automaticDavidson(block,n,k)))) {
            VectorXd diag(n);
            for (int i = 0; i < n; ++i) {
                s.check();
                diag[i] = element(i,i);
            }
            auto apply = [&](const VectorXd& x) {
                VectorXd y = diag.cwiseProduct(x);
                for (int i = 0; i < n; ++i) {
                    s.check();
                    for (int j = i + 1; j < n; ++j) {
                        const double h = element(i,j);
                        y[i] += h*x[j];
                        y[j] += h*x[i];
                    }
                }
                return y;
            };
            try {
                auto initial = CI::davidson(apply, diag, k, 1.e-9, CIWorkspaceLimit({}), 0, 200, {}, 1.e-10);
                s.check();
                return initial;
            } catch (const CI::DavidsonConvergenceError&) {
                s.check(); // never retry cancellation
                if (algorithm != Spectral::CISAlgorithm::Automatic) throw;
            }
        }
        // When the optional dense seed exceeds the old size cap, the EOM
        // eigensolver still supplies its orbital-gap and random starting block.
        if (s.singles > 1600) return {};
        MatrixXd cis(n,n);
        for (int i = 0; i < n; ++i) {
            s.check();
            for (int j = 0; j <= i; ++j) cis(i,j) = cis(j,i) = element(i,j);
        }
        s.check();
        if (!cis.allFinite()) throw std::runtime_error("Non-finite EOM initial CIS matrix");
        Eigen::SelfAdjointEigenSolver<MatrixXd> solver(cis);
        s.check();
        if (solver.info() != Eigen::Success || !solver.eigenvalues().allFinite() || !solver.eigenvectors().allFinite())
            throw std::runtime_error("EOM initial CIS solve failed");
        return {solver.eigenvalues().head(k), solver.eigenvectors().leftCols(k)};
    }

    namespace {
        using Eigen::VectorXd;
        using Eigen::MatrixXd;
        using EOM::Space;

        // Rotating a partially occupied degenerate shell changes the UHF
        // reference without exciting it. CCSD truncation can split these
        // partners by a few microhartree in either direction. A small EOM
        // energy alone is insufficient: require a singles-dominated vector
        // in the dipole-inactive common nullspace of the UHF A and B blocks.
        bool darkReferenceRotation(const Space& s, double w, const Eigen::Ref<const VectorXd>& right)
        {
            if (s.restricted || std::abs(w) > 1.e-5) return false;
            const auto x = right.head(s.singles);
            if (x.squaredNorm() < .9 * right.squaredNorm()) return false;
            VectorXd a = s.gaps.head(s.singles).cwiseProduct(x);
            VectorXd b = VectorXd::Zero(s.singles);
            Eigen::Vector3d dipole = Eigen::Vector3d::Zero();
            for (int p = 0; p < s.singles; ++p) {
                s.check();
                const auto& u = s.states[p];
                for (int axis = 0; axis < 3; ++axis)
                    dipole[axis] += s.dipole[axis](u.i, s.o + u.a) * x[p];
                for (int q = 0; q < s.singles; ++q) {
                    const auto& v = s.states[q];
                    a[p] += s.g(s.o + u.a, v.i, u.i, s.o + v.a) * x[q];
                    b[p] += s.g(s.o + u.a, s.o + v.a, u.i, v.i) * x[q];
                }
            }
            // Allow the residual of the converged EOM eigenvector.
            return a.norm() <= 1.e-8 && b.norm() <= 1.e-8 && dipole.norm() <= 1.e-8;
        }

        // UHF uses the entire delta-Ms = 0 space. In RHF, form the singlet
        // basis from E_ai and E_ai E_bj, where E_ai sums over both spins.
        // Each unordered pair of holes and particles is an independent block.
        class Sector {
            Eigen::SparseMatrix<double> q;
            int singles;

        public:
            VectorXd gaps;

            explicit Sector(const Space& s) : singles(s.singles), gaps(s.gaps)
            {
                if (!s.restricted) return;

                std::vector<Eigen::Triplet<double>> entries;
                int col = 0;
                for (int i = 0; i < s.o; i += 2)
                    for (int a = 0; a < s.v; a += 2) {
                        for (int p = 0; p < 2; ++p)
                            entries.emplace_back(s.single(i + p, a + p) - 1, col, std::sqrt(.5));
                        gaps[col++] = s.gaps[s.single(i, a) - 1];
                    }
                singles = col;

                for (int i = 0; i < s.o; i += 2)
                    for (int j = i; j < s.o; j += 2)
                        for (int a = 0; a < s.v; a += 2)
                            for (int b = a; b < s.v; b += 2) {
                                // For distinct pairs the two normalized spin sums have
                                // overlap -1/2. Orthogonalize the exchanged assignment.
                                const bool distinct = i != j && a != b;
                                const double norm = distinct || (i == j && a == b) ? 2. : std::sqrt(2.);
                                auto emit = [&](int x, int y, double weight) {
                                    for (int p = 0; p < 2; ++p)
                                        for (int r = 0; r < 2; ++r) {
                                            const int index = s.twice(i + p, j + r, x + p, y + r);
                                            if (index) entries.emplace_back(std::abs(index) - 1, col,
                                                (index > 0 ? weight : -weight) / norm);
                                        }
                                };
                                const double gap = s.eps(s.o + a) + s.eps(s.o + b) - s.eps(i) - s.eps(j);
                                emit(a, b, 1.);
                                gaps[col++] = gap;
                                if (distinct) {
                                    emit(a, b, 1. / std::sqrt(3.));
                                    emit(b, a, 2. / std::sqrt(3.));
                                    gaps[col++] = gap;
                                }
                            }
                gaps.conservativeResize(col);
                q.resize(s.size(), col);
                q.setFromTriplets(entries.begin(), entries.end());
            }

            VectorXd lift(const VectorXd& x) const {
                if (!q.rows()) return x;
                return q * x;
            }
            VectorXd project(const VectorXd& x) const {
                if (!q.rows()) return x;
                return q.transpose() * x;
            }

            MatrixXd guesses(const Space& s, int roots, Spectral::CISAlgorithm algorithm,
                             Spectral::CISAlgorithm& actual) const {
                // A wider cutoff window can switch EOM to dense. In that case
                // keep the last CIS solver that actually supplied seeds.
                if (!roots || EOM::usesDenseSolver(gaps.size(), roots) || double(gaps.size()) * roots > 8.e6) return {};
                const auto initial = EOM::cisGuesses(s, roots, algorithm);
                if (!initial.vectors.cols()) return {};
                actual = initial.products ? Spectral::CISAlgorithm::Davidson : Spectral::CISAlgorithm::Dense;
                MatrixXd guess = MatrixXd::Zero(gaps.size(), initial.vectors.cols());
                guess.topRows(singles) = initial.vectors;
                return guess;
            }
        };

        // For each component of the electronic dipole, evaluate exp(-T) D exp(T).
        // The derivative gives [Dbar,R]. Restore R Dbar and remove the reference
        // contribution with r0 = -lambda.R to get <0_L|Dbar|n_R>.
        struct Moments {
            MatrixXd fromGround, toGround;

            Moments(const Space& s, const VectorXd& t, const VectorXd& lambda)
                : fromGround(s.size(), 3), toGround(s.size(), 3)
            {
                for (int axis = 0; axis < 3; ++axis) {
                    EOM::Equations op(s, &s.dipole[axis]);
                    const auto b = op.evaluate(t);
                    fromGround.col(axis) = b;
                    VectorXd g = op.gradient(lambda) - lambda.dot(b) * lambda;
                    for (int k = s.singles; k < s.size(); ++k) {
                        const auto [i, a, j, c] = s.states[k];
                        auto product = [&](int u, int v, double sign) {
                            if (!u || !v) return;
                            g[u - 1] += sign * lambda[k] * b[v - 1];
                            g[v - 1] += sign * lambda[k] * b[u - 1];
                        };
                        product(s.single(i, a), s.single(j, c), 1.);
                        product(s.single(i, c), s.single(j, a), -1.);
                    }
                    toGround.col(axis) = g;
                }
            }

            Spectral::ElectronicTransition transition(double w, const VectorXd& l, const VectorXd& r) const
            {
                const Eigen::Vector3d a = toGround.transpose() * r;
                const Eigen::Vector3d b = fromGround.transpose() * l;
                // A truncated EOM space can yield opposite-signed moments.
                // Retain the state and the raw pair. Physical weights exclude
                // negative products and the GUI reports significant ones.
                Spectral::ElectronicTransition line;
                line.energy = w;
                line.transitionDipole = Vector3D<double>(a.x(), a.y(), a.z());
                line.reverseTransitionDipole.emplace(b.x(), b.y(), b.z());
                if (!std::isfinite(w) || w <= 0. || !std::isfinite(w * line.getSignedDipoleStrength()))
                    throw std::runtime_error("Invalid EOM excitation energy or transition moment");
                return line;
            }
        };
    }

    EOMCCSD::EOMCCSD(RestrictedHartreeFock& hf)
        : reference(Spectral::ElectronicSpectrum::captureReference(hf)), cc(hf) {}

    EOMCCSD::EOMCCSD(UnrestrictedHartreeFock& hf)
        : reference(Spectral::ElectronicSpectrum::captureReference(hf)), cc(hf) {}

    Spectral::ElectronicSpectrum EOMCCSD::spectrum(Spectral::ExcitationLimits limits, bool triples)
    {
        return evaluate(limits, triples, false);
    }

    double EOMCCSD::excitationEnergy(int root, bool triples)
    {
        if (root <= 0) throw std::invalid_argument("EOM root numbers start at 1");
        auto result = evaluate({root, 0.}, triples, true);
        if (result.transitions.empty()) throw std::runtime_error("Requested EOM root is unavailable. Try a lower root.");
        return result.transitions.front().energy;
    }

    Spectral::ElectronicSpectrum EOMCCSD::evaluate(Spectral::ExcitationLimits limits, bool triples, bool lastEnergyOnly)
    {
        limits.validate();
        Spectral::ElectronicSpectrum result;
        result.reference = reference;
        const auto& s = cc.space();
        s.check();
        if (!s.size()) return result;
        const Sector sector(s);
        const int dimension = int(sector.gaps.size());
        const int requested = limits.maxStates ? (std::min)(limits.maxStates, dimension) : dimension;
        if (lastEnergyOnly && requested < limits.maxStates) return result;
        if (!limits.cutoffEV && requested > 1024)
            throw std::length_error("Too many EOM states. Specify a small excited-state count.");

        cc.solve();
        auto& eq = cc.equations;
        std::optional<EOM::Triples> correction;
        if (triples && s.o >= 3 && s.v >= 3) {
            correction.emplace(s, cc.amplitudes());
            eq.evaluate(correction->corrected);
        }

        auto apply = [&](const VectorXd& x, bool transpose) {
            const auto full = sector.lift(x);
            auto out = eq.action(full, transpose);
            if (correction) correction->addAction(out, full, transpose);
            return sector.project(out);
        };
        auto right = [&](const VectorXd& x) { return apply(x, false); };
        auto left = [&](const VectorXd& x) { return apply(x, true); };

        // For a cutoff-only request grow the search until the first excluded
        // root. Never report a silently truncated spectrum at the memory cap.
        int count = limits.cutoffEV ? (std::min)(requested, 8) : requested;
        EOM::Eigenstates roots;
        int first = 0, end = 0;
        while (true) {
            if (count > 1024)
                throw std::length_error("Too many EOM states. Specify a small excited-state count.");
            const auto seeds = sector.guesses(s, count, limits.cisAlgorithm, result.cisAlgorithm);
            // Different starting blocks can round the same boundary root
            // to opposite sides of its inclusive cutoff, as in iterative CIS.
            double cutoff = limits.cutoffEV;
            if (limits.cutoffEV && !EOM::usesDenseSolver(dimension,count))
                cutoff += 1.e-12*(std::max)(1.,limits.cutoffEV);
            // Conversion back to Hartree may round down an exact boundary
            // line. Keep one extra ulp and make the inclusive decision in eV.
            constexpr double unlimited = (std::numeric_limits<double>::infinity)();
            roots = EOM::diagonalize(right, left, sector.gaps, count, seeds, false,
                cutoff ? std::nextafter(cutoff / Hartree, unlimited) : unlimited);
            end = int(roots.energies.size());
            while (cutoff && end && roots.energies[end - 1] * Hartree > cutoff) --end;
            first = 0;
            while (first < end && darkReferenceRotation(s, roots.energies[first], roots.right.col(first)))
                ++first;
            if (first < end && roots.energies[first] <= 0.)
                throw std::runtime_error("Nonpositive EOM excitation. Check HF stability.");
            // Count positive parents for both scans and spectra. Excluded
            // reference partners must not use up a requested excited state.
            if (end < count || count == dimension || end - first >= requested) break;
            count = (std::min)(first + (std::min)(requested, dimension - first), 2 * count);
        }
        end = first + (std::min)(requested, end - first);
        if (end == first || (lastEnergyOnly && end - first < requested)) return result;

        // A bond scan needs only the requested energy, even for a dark
        // state. Skip lambda, transition dipoles and all other star shifts.
        if (lastEnergyOnly) {
            const int k = end - 1;
            double w = roots.energies[k];
            if (correction) w += correction->shift(w, sector.lift(roots.left.col(k)), sector.lift(roots.right.col(k)));
            if (!std::isfinite(w) || w <= 0.) throw std::runtime_error("Invalid corrected EOM excitation");
            result.transitions.emplace_back().energy = w;
            return result;
        }

        // J^T lambda = -dE/dt. With (T)(a)* use the relaxed singles and
        // doubles vectors for both moments. No explicit triples dipole terms.
        const auto lambda = sector.lift(EOM::solveLinear(left, sector.gaps, -sector.project(eq.gradient())));
        const Moments dipoles(s, correction ? correction->corrected : cc.amplitudes(), lambda);
        for (int k = first; k < end; ++k) {
            s.check();
            const auto l = sector.lift(roots.left.col(k));
            const auto r = sector.lift(roots.right.col(k));
            double w = roots.energies[k];
            if (correction) w += correction->shift(w, l, r);
            result.transitions.push_back(dipoles.transition(w, l, r));
            result.transitions.back().eomParentRoot = k - first + 1;
        }
        // The star shift can reorder roots. Preserve the chart's assumption
        // that adjacent transitions are ordered by the final photon energy.
        std::stable_sort(result.transitions.begin(), result.transitions.end(),
            [](const auto& a, const auto& b) { return a.energy < b.energy; });
        for (unsigned int k = 0; k < result.transitions.size(); ++k)
            result.transitions[k].upperState = k + 1;
        return result;
    }
}
