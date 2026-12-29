#include "stdafx.h"
#include "UnrestrictedConfigurationInteractionSingles.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "CISAmplitudeMap.h"
#include "CISRoots.h"
#include "CISDCorrection.h"
#include "TDHFDavidson.h"

#include <string>
#include <stdexcept>
#include <cmath>
#include <algorithm>
#include <map>
#include <utility>
#include <Eigen/Eigenvalues>

namespace HartreeFock {

    UnrestrictedConfigurationInteractionSingles::UnrestrictedConfigurationInteractionSingles(const UnrestrictedHartreeFock& hf)
        : m_HartreeFock(hf)
    {}

    std::vector<UnrestrictedConfigurationInteractionSingles::Excitation> UnrestrictedConfigurationInteractionSingles::getExcitations() const
    {
        const auto& hf = m_HartreeFock;

        const auto ref = Spectral::ElectronicSpectrum::captureReference(hf);

        const int n = hf.numberOfOrbitals;

        std::vector<Excitation> excitations;

        auto appendExcitations =
            [&](Spin spin, const std::vector<bool>& occupied)
            {
                for (int i = 0; i < n; ++i)
                {
                    if (!occupied[i])
                        continue;

                    for (int a = 0; a < n; ++a)
                    {
                        if (occupied[a])
                            continue;

                        excitations.push_back({ spin, i, a });
                    }
                }
            };

        appendExcitations(Spin::Alpha, ref.occupiedAlpha);
        appendExcitations(Spin::Beta, ref.occupiedBeta);

        return excitations;
    }

    Eigen::MatrixXd UnrestrictedConfigurationInteractionSingles::getAlphaBetaOverlap() const
    {
        const auto& hf = m_HartreeFock;
        const auto& S = hf.GetOverlapMatrix().matrix;
        const int n = hf.numberOfOrbitals;

        if (n <= 0 || hf.Cplus.rows() != n || hf.Cplus.cols() != n ||
            hf.Cminus.rows() != n || hf.Cminus.cols() != n ||
            S.rows() != n || S.cols() != n || !hf.Cplus.allFinite() ||
            !hf.Cminus.allFinite() || !S.allFinite())
            throw std::logic_error("Invalid UHF coefficients or AO overlap matrix");

        const Eigen::MatrixXd overlap = hf.Cplus.transpose() * S * hf.Cminus;

        if (!overlap.allFinite())
            throw std::runtime_error("Invalid alpha-beta MO overlap matrix");

        return overlap;
    }

    double UnrestrictedConfigurationInteractionSingles::getGroundStateSpinSquared() const
    {
        const auto& hf = m_HartreeFock;
        const auto ref = Spectral::ElectronicSpectrum::captureReference(hf);

        const double nAlpha = hf.nrOccupiedLevelsPlus;
        const double nBeta = hf.nrOccupiedLevelsMinus;

        const double ms = 0.5 * (nAlpha - nBeta);
        const auto overlap = getAlphaBetaOverlap();
        const int n = hf.numberOfOrbitals;

        double sum = 0.;

        for (int i = 0; i < n; ++i)
        {
            if (!ref.occupiedAlpha[i])
                continue;

            for (int j = 0; j < n; ++j)
            {
                if (!ref.occupiedBeta[j])
                    continue;

                const double value = overlap(i, j);

                sum += value * value;
            }
        }

        const double spinSquared = ms * (ms + 1.) + nBeta - sum;

        if (!std::isfinite(spinSquared))
            throw std::runtime_error("Invalid UHF spin expectation value");

        return spinSquared;
    }

    Eigen::MatrixXd UnrestrictedConfigurationInteractionSingles::getUCISMatrix() const
    {
        const auto excitations = getExcitations();

        MOIntegrals eri(m_HartreeFock);

        return buildA(excitations, eri);
    }

    auto UnrestrictedConfigurationInteractionSingles::hamiltonian(
        const std::vector<Excitation>& excitations, MOIntegrals& eri) const
    {
        const auto& hf = m_HartreeFock;
        const int n = hf.numberOfOrbitals;
        if (hf.eigenvalsplus.size() != n || hf.eigenvalsminus.size() != n ||
            !hf.eigenvalsplus.allFinite() || !hf.eigenvalsminus.allFinite())
            throw std::logic_error("Invalid UHF orbital energies");

        return CISOperator{ static_cast<Eigen::Index>(excitations.size()), hf.terminate,
            [&hf, &excitations, &eri](Eigen::Index row, Eigen::Index col) {
                const auto [sigma, i, a] = excitations[row];
                const auto [tau, j, b] = excitations[col];
                // Both spin channels contribute to Coulomb, only like spins to exchange.
                double value = eri.get(sigma, a, i, tau, j, b);
                if (sigma == tau) value -= eri.get(sigma, a, b, tau, j, i);
                if (row == col) {
                    const auto& eps = sigma == Spin::Alpha ? hf.eigenvalsplus : hf.eigenvalsminus;
                    value += eps(a) - eps(i);
                }
                if (!std::isfinite(value)) throw std::runtime_error("Non-finite UCIS matrix element");
                return value;
            } };
    }

    Eigen::MatrixXd UnrestrictedConfigurationInteractionSingles::buildA(
        const std::vector<Excitation>& excitations, MOIntegrals& eri) const
    {
        return hamiltonian(excitations, eri).matrix();
    }

    CISRoots UnrestrictedConfigurationInteractionSingles::unrestrictedRoots(Spectral::ExcitationLimits limits) const
    {
        const auto excitations = getExcitations();
        MOIntegrals eri(m_HartreeFock);
        return hamiltonian(excitations, eri).solve(CISRoots::Channel::Unrestricted, limits);
    }

    UnrestrictedConfigurationInteractionSingles::UTDHFBlocks UnrestrictedConfigurationInteractionSingles::getUTDHFBlocks() const
    {
        const auto excitations = getExcitations();

        MOIntegrals eri(m_HartreeFock);

        return {
            buildA(excitations, eri),
            buildB(excitations, eri)
        };
    }

    auto UnrestrictedConfigurationInteractionSingles::coupling(
        const std::vector<Excitation>& excitations, MOIntegrals& eri) const
    {
        return CISOperator{ static_cast<Eigen::Index>(excitations.size()), m_HartreeFock.terminate,
            [&excitations,&eri](Eigen::Index row, Eigen::Index col) {
                const auto [sigma, i, a] = excitations[row];
                const auto [tau, j, b] = excitations[col];

                // Equal-spin direct and exchange terms cancel.
                if (sigma == tau && (i == j || a == b))
                    return 0.;

                // (ai|bj) = (ai|jb) for real orbitals.
                // Reuse the Coulomb integral cached by buildA().
                double value = eri.get(sigma, a, i, tau, j, b);

                // Exchange contribution: -(aj|bi)
                if (sigma == tau)
                    value -= eri.get(sigma, a, j, tau, b, i);

                if (!std::isfinite(value))
                    throw std::runtime_error("Non-finite UTDHF B matrix element");

                return value;
            } };
    }

    Eigen::MatrixXd UnrestrictedConfigurationInteractionSingles::buildB(const std::vector<Excitation>& excitations, MOIntegrals& eri) const
    {
        return coupling(excitations,eri).matrix();
    }

    Eigen::MatrixXd UnrestrictedConfigurationInteractionSingles::getOccupiedVirtualPositionMatrix() const
    {
        const auto& hf = m_HartreeFock;

        const auto ex = getExcitations();
        const auto& r = hf.GetMomentMatrix();

        const int n = hf.numberOfOrbitals;

        auto valid = [n](const Eigen::MatrixXd& M)
            {
                return M.rows() == n &&
                    M.cols() == n &&
                    M.allFinite();
            };

        if (!valid(hf.Cplus) || !valid(hf.Cminus))
            throw std::logic_error("Invalid UHF coefficients");

        Eigen::MatrixXd ov(static_cast<Eigen::Index>(ex.size()), 3);

        if (ov.rows() == 0)
            return ov;

        auto fillAxis = [&](int axis, const Eigen::MatrixXd& ao)
            {
                if (!valid(ao))
                    throw std::logic_error("Invalid AO position matrix");

                const Eigen::MatrixXd alpha = hf.Cplus.transpose() * ao * hf.Cplus;
                const Eigen::MatrixXd beta = hf.Cminus.transpose() * ao * hf.Cminus;

                for (Eigen::Index row = 0; row < ov.rows(); ++row)
                {
                    const auto [spin, i, a] = ex[row];

                    ov(row, axis) = spin == Spin::Alpha ? alpha(i, a) : beta(i, a);
                }
            };

        fillAxis(0, r.matrix);
        fillAxis(1, r.matrixY);
        fillAxis(2, r.matrixZ);

        if (!ov.allFinite())
            throw std::runtime_error("Non-finite UHF position integrals");

        return ov;
    }

    static void appendUnrestrictedTransitions(Spectral::ElectronicSpectrum& spectrum, const Eigen::MatrixXd& ov,
        const Eigen::VectorXd& energies, const Eigen::MatrixXd& amplitudes, Spectral::ExcitationLimits limits,
        Eigen::Index first, Eigen::Index rootOffset = 0)
    {
        if (ov.cols() != 3 || ov.rows() != amplitudes.rows() || amplitudes.cols() != energies.size())
            throw std::logic_error("Inconsistent transition dimensions");

        Eigen::Index count = 0;
        while (first + count < energies.size() && limits.allows(count, energies(first + count)))
            ++count;
        if (count == 0)
            return;

        const Eigen::MatrixXd mu = -(ov.transpose() * amplitudes.middleCols(first, count));
        if (!mu.allFinite())
            throw std::runtime_error("Non-finite transition data");

        spectrum.transitions.reserve(count);
        for (Eigen::Index k = 0; k < count; ++k)
        {
            Spectral::ElectronicTransition tr;
            tr.lowerState = 0;
            tr.upperState = static_cast<unsigned int>(rootOffset + first + k + 1);
            tr.energy = energies(first + k);
            tr.transitionDipole = Vector3D<double>(mu(0, k), mu(1, k), mu(2, k));

            spectrum.transitions.push_back(tr);
        }
    }

    namespace {
        using Determinant = std::vector<bool>;

        int applyOneBody(Determinant& det, int from, int to)
        {
            if (!det[from] || det[to])
                return 0;

            const int lo = (std::min)(from, to);
            const int hi = (std::max)(from, to);

            const auto between = std::count(det.begin() + lo + 1, det.begin() + hi, true);

            det[from] = false;
            det[to] = true;

            return between % 2 ? -1 : 1;
        }
    }

    Eigen::VectorXd UnrestrictedConfigurationInteractionSingles::buildUCISSpinSquared(const Spectral::SpectrumReference& ref, const Eigen::MatrixXd& X) const
    {
        const auto& hf = m_HartreeFock;
        const int n = hf.numberOfOrbitals;

        const auto ex = getExcitations();
        const auto O = getAlphaBetaOverlap();

        if (X.rows() != static_cast<Eigen::Index>(ex.size()))
            throw std::logic_error("Incorrect UCIS amplitude dimensions");

        Determinant ground = ref.occupiedAlpha;

        ground.insert(ground.end(), ref.occupiedBeta.begin(), ref.occupiedBeta.end());

        using Term = std::pair<Eigen::Index, double>;

        std::map<Determinant, std::vector<Term>> raised;

        for (Eigen::Index row = 0; row < X.rows(); ++row)
        {
            if (hf.terminate)
                throw std::runtime_error("UCIS spin calculation cancelled");

            const auto [spin, i, a] = ex[row];
            const int offset = spin == Spin::Alpha ? 0 : n;
            auto excited = ground;
            const int sign = applyOneBody(excited, offset + i, offset + a);

            if (!sign)
                throw std::logic_error("Invalid UCIS excitation");

            for (int q = 0; q < n; ++q)
            {
                if (!excited[n + q])
                    continue;

                for (int p = 0; p < n; ++p)
                {
                    if (excited[p] || O(p, q) == 0.)
                        continue;

                    auto dest = excited;
                    const int flip = applyOneBody(dest, n + q, p);

                    raised[dest].emplace_back(row, sign * flip * O(p, q));
                }
            }
        }

        const double na = hf.nrOccupiedLevelsPlus;
        const double nb = hf.nrOccupiedLevelsMinus;

        const double ms = 0.5 * (na - nb);

        Eigen::VectorXd s2 = Eigen::VectorXd::Constant(X.cols(), ms * (ms + 1.));

        Eigen::RowVectorXd amplitude(X.cols());

        for (const auto& entry : raised)
        {
            if (hf.terminate)
                throw std::runtime_error("UCIS spin calculation cancelled");

            amplitude.setZero();

            for (const auto& [row, weight] : entry.second)
                amplitude += weight * X.row(row);

            s2.array() += amplitude.transpose().array().square();
        }

        if (!s2.allFinite())
            throw std::runtime_error("Invalid UCIS spin expectation value");

        return s2;
    }

    Spectral::ElectronicSpectrum UnrestrictedConfigurationInteractionSingles::getUCISSpectrum(Eigen::VectorXd* spinSquared, Spectral::ExcitationLimits limits) const
    {
        return buildUCISSpectrum(false, spinSquared, limits);
    }

    Spectral::ElectronicSpectrum UnrestrictedConfigurationInteractionSingles::getUCISDSpectrum(Eigen::VectorXd* spinSquared, Spectral::ExcitationLimits limits) const
    {
        return buildUCISSpectrum(true, spinSquared, limits);
    }

    double UnrestrictedConfigurationInteractionSingles::getUCISDEnergy(int root) const
    {
        if (root <= 0) throw std::invalid_argument("CIS(D) root numbers start at 1");
        const auto result = buildUCISSpectrum(true, nullptr, {root, 0.}, true);
        if (result.transitions.empty()) throw std::runtime_error("Requested CIS parent root is unavailable. Try a lower root.");
        return result.transitions.front().energy;
    }

    Spectral::ElectronicSpectrum UnrestrictedConfigurationInteractionSingles::buildUCISSpectrum(bool withDoubles, Eigen::VectorXd* spinSquared, Spectral::ExcitationLimits limits, bool lastParentOnly) const
    {
        limits.validate();
        if (m_HartreeFock.terminate) throw std::runtime_error("UCIS calculation cancelled");
        Spectral::ElectronicSpectrum spectrum;

        spectrum.reference = Spectral::ElectronicSpectrum::captureReference(m_HartreeFock);

        const auto excitations = getExcitations();
        if (excitations.empty())
        {
            if (spinSquared)
                spinSquared->resize(0);

            return spectrum;
        }

        // The optional spin vector is indexed by every original root, even
        // when only a few transitions are requested.
        if (spinSquared) limits.cisAlgorithm = Spectral::CISAlgorithm::Dense;
        MOIntegrals eri(m_HartreeFock);
        const auto roots = hamiltonian(excitations, eri).solve(CISRoots::Channel::Unrestricted, limits);
        spectrum.cisAlgorithm = roots.algorithm;
        const auto& energies = roots.eigenvalues();

        const auto ov = getOccupiedVirtualPositionMatrix();

        limits.cutoffEV = roots.cutoff(limits);
        appendUnrestrictedTransitions(spectrum, ov, energies, roots.eigenvectors(), limits, roots.first);

        if (spinSquared)
            *spinSquared = buildUCISSpinSquared(spectrum.reference, roots.eigenvectors());

        if (!withDoubles || spectrum.transitions.empty())
            return spectrum;

        // A scan follows the requested positive parent, before the
        // correction can reorder states. Only evaluate its denominators.
        if (lastParentOnly) {
            if (spectrum.transitions.size() != static_cast<size_t>(limits.maxStates))
                throw std::runtime_error("Requested CIS parent root is unavailable. Try a lower root.");
            spectrum.transitions.erase(spectrum.transitions.begin(), spectrum.transitions.end() - 1);
        }

        SpinOrbitalMP2 mp2(m_HartreeFock, eri);

        const CISAmplitudeMap map(mp2.space(), *this);

        const CISDCorrection correction(mp2);

        for (auto& tr : spectrum.transitions)
        {
            if (m_HartreeFock.terminate)
                throw std::runtime_error("UCIS(D) calculation cancelled");

            const Eigen::Index k = static_cast<Eigen::Index>(tr.upperState) - 1;

            const auto b = map.expand(roots.eigenvectors().col(k));

            try
            {
                tr.energy = correction.compute(energies(k), b).correctedEnergy();
            }
            catch (const std::domain_error& error)
            {
                throw std::domain_error(std::string(error.what()) + " for UCIS state " + std::to_string(tr.upperState) + " (" + std::to_string(tr.getEnergyEV()) + " eV).");
            }
        }

        if (m_HartreeFock.terminate)
            throw std::runtime_error("UCIS(D) calculation cancelled");

        std::stable_sort(spectrum.transitions.begin(), spectrum.transitions.end(),
            [](const auto& a, const auto& b)
            {
                return a.energy < b.energy;
            });

        return spectrum;
    }


    Eigen::Index UnrestrictedConfigurationInteractionSingles::removeDarkZeroModes(
        Eigen::MatrixXd& A, Eigen::MatrixXd& B, Eigen::MatrixXd& ov)
    {
        if (A.rows() != A.cols() || B.rows() != A.rows() || B.cols() != A.cols() ||
            ov.rows() != A.rows() || ov.cols() != 3)
            throw std::invalid_argument("Invalid UTDHF zero-mode dimensions");
        if (!A.rows()) return 0;
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(A);

        if (es.info() != Eigen::Success || !es.eigenvalues().allFinite() || !es.eigenvectors().allFinite())
            throw std::runtime_error("UTDHF zero-mode analysis failed");

        const auto& d = es.eigenvalues();

        constexpr double energyTol = TDHF::darkEnergyTolerance;

        if (d(0) < -energyTol)
            throw std::runtime_error("UTDHF reference has a negative A eigenvalue");

        Eigen::Index k = 0;

        while (k < d.size() && d(k) <= energyTol)
            ++k;

        if (k == 0)
            return 0;

        const auto Z = es.eigenvectors().leftCols(k);

        if (!((A * Z).colwise().norm().maxCoeff() <= energyTol && (B * Z).norm() <= energyTol &&
            (ov.transpose() * Z).norm() <= TDHF::darkPositionTolerance))
            throw std::runtime_error("UTDHF zero modes are coupled or dipole-active");

        const auto keep = d.size() - k;
        const auto Q = es.eigenvectors().rightCols(keep);

        A = d.tail(keep).asDiagonal();
        // The orthogonal projection can introduce roundoff even though buildB
        // mirrors its two triangles. Check skew against the unprojected scale.
        const Eigen::MatrixXd projectedB = Q.transpose() * B * Q;
        if (!projectedB.allFinite() || (projectedB - projectedB.transpose()).norm() > 1e-9 * B.norm())
            throw std::runtime_error("Invalid or asymmetric projected UTDHF B matrix");
        B = (projectedB + projectedB.transpose()) * 0.5;
        ov = (Q.transpose() * ov).eval();

        return k;
    }

    Spectral::ElectronicSpectrum UnrestrictedConfigurationInteractionSingles::getUTDHFSpectrum(
        Spectral::ExcitationLimits limits) const
    {
        limits.validate();
        if (m_HartreeFock.terminate) throw std::runtime_error("UTDHF calculation cancelled");
        Spectral::ElectronicSpectrum spectrum;

        spectrum.reference = Spectral::ElectronicSpectrum::captureReference(m_HartreeFock);

        const auto excitations = getExcitations();
        if (excitations.empty()) return spectrum;
        MOIntegrals eri(m_HartreeFock);
        const auto a = hamiltonian(excitations,eri);
        const auto b = coupling(excitations,eri);
        auto ov = getOccupiedVirtualPositionMatrix();
        if (auto result = TDHF::selected({a.size,a.cancel,a.element,b.element},limits,&ov)) {
            spectrum.cisAlgorithm = Spectral::CISAlgorithm::Davidson;
            if (!result->modes.energies.size()) return spectrum;
            limits.cutoffEV = result->cutoffEV;
            appendUnrestrictedTransitions(spectrum, ov, result->modes.energies,
                result->modes.xPlusY, limits, 0, result->skipped);
            return spectrum;
        }
        spectrum.cisAlgorithm = Spectral::CISAlgorithm::Dense;
        auto A = a.matrix();
        auto B = b.matrix();
        const auto skipped = removeDarkZeroModes(A, B, ov);

        if (A.rows() == 0)
            return spectrum;

        using CIS = RestrictedConfigurationIInteractionSingles;

        const auto modes = CIS::solveSymmetricTDHF(A, B);

        if (m_HartreeFock.terminate)
            throw std::runtime_error("UTDHF spectrum calculation cancelled");

        appendUnrestrictedTransitions(spectrum, ov, modes.energies, modes.xPlusY, limits,
            FirstPositiveUnrestrictedRoot(modes.energies, 0.), skipped);

        return spectrum;
    }

}
