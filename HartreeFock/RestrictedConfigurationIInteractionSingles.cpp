#include "stdafx.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "CISAmplitudeMap.h"
#include "CISRoots.h"
#include "CISDCorrection.h"
#include "TDHFDavidson.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <Eigen/Eigenvalues>

namespace HartreeFock {

	RestrictedConfigurationIInteractionSingles::RestrictedConfigurationIInteractionSingles(const RestrictedHartreeFock* hf)
		: m_HartreeFock(hf), numberOfSpinOrbitals(0), numberOfOccupiedSpinOrbitals(0)
	{		
	}

	bool RestrictedConfigurationIInteractionSingles::Init()
	{
		if (!m_HartreeFock) return false;

		// Build the entire replacement before releasing the previous state.
		auto molecular = std::make_unique<GaussianIntegrals::MolecularOrbitalsIntegralsRepository>(
			m_HartreeFock->integralsRepository);
		auto spin = std::make_unique<GaussianIntegrals::SpinOrbitalsElectronElectronIntegralsRepository>(
			m_HartreeFock->numberOfOrbitals);
		spin->Compute(*molecular, m_HartreeFock->C);
		// Diffuse basis functions can amplify roundoff in C^T h C. Check its
		// relative skew before restoring symmetry, leaving the CIS and TDHF
		// checks on the assembled matrices unchanged.
		const Eigen::MatrixXd core = m_HartreeFock->C.transpose() * m_HartreeFock->h * m_HartreeFock->C;
		if (!core.allFinite() || !core.isApprox(core.transpose(), 1e-9))
			throw std::runtime_error("Invalid or asymmetric MO core Hamiltonian");
		auto fock = getSpinOrbitalFockMatrix((core + core.transpose()) * 0.5, *spin);

		numberOfSpinOrbitals = 2 * m_HartreeFock->numberOfOrbitals;
		numberOfOccupiedSpinOrbitals = 2 * m_HartreeFock->nrOccupiedLevels;
		m_molecularEEintegrals = std::move(molecular);
		m_spinOrbitalBasisIntegrals = std::move(spin);
		f = std::move(fock);

		return true;
	}


    MOPositionMatrices RestrictedConfigurationIInteractionSingles::getMOPositionMatrices() const
    {
        const auto* hf = m_HartreeFock;

        if (!hf || hf->terminate || !hf->converged || !std::isfinite(hf->GetTotalEnergy()))
            throw std::logic_error("A converged RHF reference is required");

        const auto& C = hf->C;
        const auto& r = hf->GetMomentMatrix();

        const int n = hf->numberOfOrbitals;

        if (n <= 0 || C.rows() != n || C.cols() != n || !C.allFinite())
            throw std::logic_error("Invalid RHF coefficients");

        auto toMO = [&C](const Eigen::MatrixXd& ao) -> Eigen::MatrixXd
            {
                if (ao.rows() != C.rows() || ao.cols() != C.rows() || !ao.allFinite())
                    throw std::logic_error("Invalid AO position matrix");

                return C.transpose() * ao * C;
            };

        return {
            toMO(r.matrix),
            toMO(r.matrixY),
            toMO(r.matrixZ)
        };
    }


    std::vector<std::pair<int, int>> RestrictedConfigurationIInteractionSingles::getSpatialExcitations() const
    {
        const auto* hf = m_HartreeFock;

        if (!hf || hf->numberOfOrbitals <= 0)
            throw std::logic_error("Invalid RHF reference");

        const int n = hf->numberOfOrbitals;
        const auto& mask = hf->occupied;

        if (mask.size() > static_cast<std::size_t>(n))
            throw std::logic_error("Occupation mask exceeds orbital count");

        std::vector<int> occ, virt;

        for (int p = 0; p < n; ++p)
        {
            if (p < static_cast<int>(mask.size()) && mask[p])
                occ.push_back(p);
            else
                virt.push_back(p);
        }

        if (occ.size() != hf->nrOccupiedLevels)
            throw std::logic_error("Inconsistent RHF occupation count");

        // Match getSpinAdaptedCISSinglet(): occupied outer, virtual inner.
        std::vector<std::pair<int, int>> pairs;
        pairs.reserve(occ.size() * virt.size());
        for (int i : occ)
            for (int a : virt)
                pairs.emplace_back(i, a);

        return pairs;
    }


    auto RestrictedConfigurationIInteractionSingles::spinAdaptedHamiltonian(
        const std::vector<std::pair<int, int>>& pairs, SpinChannel channel) const
    {
        if (!m_molecularEEintegrals || !m_spinOrbitalBasisIntegrals)
            throw std::logic_error("Call cis.Init() first");
        return CISOperator{ static_cast<Eigen::Index>(pairs.size()), m_HartreeFock->terminate,
            [this, &pairs, channel](Eigen::Index row, Eigen::Index col) {
                const auto [i, a] = pairs[row];
                const auto [j, b] = pairs[col];
                const auto& c = m_HartreeFock->C;
                double value = -m_molecularEEintegrals->getElectronElectron(a, b, j, i, c);
                if (channel == SpinChannel::Singlet)
                    value += 2. * m_molecularEEintegrals->getElectronElectron(a, i, j, b, c);
                // Retain off-diagonal Fock terms for noncanonical orbitals.
                if (i == j) value += f(2*a, 2*b);
                if (a == b) value -= f(2*i, 2*j);
                return value;
            } };
    }

    Eigen::MatrixXd RestrictedConfigurationIInteractionSingles::getSpinAdaptedCISSinglet()
    {
        const auto pairs = getSpatialExcitations();
        return spinAdaptedHamiltonian(pairs, SpinChannel::Singlet).matrix();
    }

    Eigen::MatrixXd RestrictedConfigurationIInteractionSingles::getSpinAdaptedCISTriplet()
    {
        const auto pairs = getSpatialExcitations();
        return spinAdaptedHamiltonian(pairs, SpinChannel::Triplet).matrix();
    }

    CISRoots RestrictedConfigurationIInteractionSingles::singletRoots(Spectral::ExcitationLimits limits)
    {
        return spinAdaptedRoots(limits, SpinChannel::Singlet);
    }

    CISRoots RestrictedConfigurationIInteractionSingles::tripletRoots(Spectral::ExcitationLimits limits)
    {
        return spinAdaptedRoots(limits, SpinChannel::Triplet);
    }

    CISRoots RestrictedConfigurationIInteractionSingles::spinAdaptedRoots(
        Spectral::ExcitationLimits limits, SpinChannel channel)
    {
        const auto pairs = getSpatialExcitations();
        if (numberOfSpinOrbitals != 2 * m_HartreeFock->numberOfOrbitals ||
            numberOfOccupiedSpinOrbitals != 2 * static_cast<int>(m_HartreeFock->nrOccupiedLevels))
            throw std::logic_error("RHF dimensions changed. Repeat cis.Init()");
        const auto kind = channel == SpinChannel::Triplet ? CISRoots::Channel::Triplet : CISRoots::Channel::Singlet;
        return spinAdaptedHamiltonian(pairs, channel).solve(kind, limits);
    }

    Eigen::MatrixXd RestrictedConfigurationIInteractionSingles::getOccupiedVirtualPositionMatrix() const
    {
        const auto pairs = getSpatialExcitations();
        const auto r = getMOPositionMatrices();
        Eigen::MatrixXd ov(static_cast<Eigen::Index>(pairs.size()), 3);

        for (Eigen::Index row = 0; row < ov.rows(); ++row)
        {
            const auto [i, a] = pairs[row];
            ov.row(row) << r.x(i, a), r.y(i, a), r.z(i, a);
        }

        return ov;
    }

    // CIS uses X. TDHF uses the metric-normalized X + Y.
    static void appendSingletTransitions(Spectral::ElectronicSpectrum& spectrum, const Eigen::MatrixXd& ov,
        const Eigen::VectorXd& energies, const Eigen::MatrixXd& amplitudes, Spectral::ExcitationLimits limits)
    {
        if (ov.cols() != 3 || ov.rows() != amplitudes.rows() ||
            amplitudes.cols() != energies.size())
            throw std::logic_error("Inconsistent singlet transition dimensions");

        Eigen::Index count = 0;
        while (count < energies.size() && limits.allows(count, energies(count)))
            ++count;
        if (count == 0)
            return;

        const Eigen::MatrixXd mu = -std::sqrt(2.) * (ov.transpose() * amplitudes.leftCols(count));
        if (!mu.allFinite())
            throw std::runtime_error("Invalid singlet transition dipoles");

        spectrum.transitions.reserve(count);
        for (Eigen::Index n = 0; n < count; ++n)
        {
            Spectral::ElectronicTransition tr;
            tr.lowerState = 0;
            tr.upperState = static_cast<unsigned int>(n + 1);
            tr.energy = energies(n);
            tr.transitionDipole = Vector3D<double>(mu(0, n), mu(1, n), mu(2, n));
            spectrum.transitions.emplace_back(std::move(tr));
        }
    }


    Spectral::ElectronicSpectrum RestrictedConfigurationIInteractionSingles::getSingletCISSpectrum(Spectral::ExcitationLimits limits)
    {
        return buildSingletCISSpectrum(false, limits);
    }

    Spectral::ElectronicSpectrum RestrictedConfigurationIInteractionSingles::getSingletCISDSpectrum(Spectral::ExcitationLimits limits)
    {
        return buildSingletCISSpectrum(true, limits);
    }

    double RestrictedConfigurationIInteractionSingles::getSingletCISDEnergy(int root)
    {
        if (root <= 0) throw std::invalid_argument("CIS(D) root numbers start at 1");
        const auto result = buildSingletCISSpectrum(true, {root, 0.}, true);
        if (result.transitions.empty()) throw std::runtime_error("Requested CIS parent root is unavailable. Try a lower root.");
        return result.transitions.front().energy;
    }

    Spectral::ElectronicSpectrum RestrictedConfigurationIInteractionSingles::buildSingletCISSpectrum(bool withDoubles, Spectral::ExcitationLimits limits, bool lastParentOnly)
    {
        limits.validate();
        if (!m_molecularEEintegrals || !m_spinOrbitalBasisIntegrals)
            throw std::logic_error("Call cis.Init() first");
        if (m_HartreeFock->terminate) throw std::runtime_error("CIS calculation cancelled");

        const auto ov = getOccupiedVirtualPositionMatrix();
        auto& hf = *m_HartreeFock;

        if (numberOfSpinOrbitals != 2 * hf.numberOfOrbitals || numberOfOccupiedSpinOrbitals != 2 * static_cast<int>(hf.nrOccupiedLevels))
            throw std::logic_error("RHF dimensions changed. Repeat cis.Init()");

        Spectral::ElectronicSpectrum spectrum;
        spectrum.reference = Spectral::ElectronicSpectrum::captureReference(hf);

        if (ov.rows() == 0)
            return spectrum;

        const auto roots = singletRoots(limits);
        spectrum.cisAlgorithm = roots.algorithm;
        const auto& energies = roots.eigenvalues();

        // Select before building MP2 intermediates or evaluating any doubles denominators.
        limits.cutoffEV = roots.cutoff(limits);
        appendSingletTransitions(spectrum, ov, energies, roots.eigenvectors(), limits);

        if (!withDoubles || spectrum.transitions.empty())
            return spectrum;

        // A scan follows the requested positive parent, before the
        // correction can reorder states. Only evaluate its denominators.
        if (lastParentOnly) {
            if (spectrum.transitions.size() != static_cast<size_t>(limits.maxStates))
                throw std::runtime_error("Requested CIS parent root is unavailable. Try a lower root.");
            spectrum.transitions.erase(spectrum.transitions.begin(), spectrum.transitions.end() - 1);
        }

        SpinOrbitalMP2 mp2(hf, m_molecularEEintegrals.get());
        const CISAmplitudeMap map(mp2.space(), *this);
        const CISDCorrection correction(mp2);

        for (auto& tr : spectrum.transitions)
        {
            if (hf.terminate)
                throw std::runtime_error("CIS(D) calculation cancelled");

            const Eigen::Index k =
                static_cast<Eigen::Index>(tr.upperState) - 1;

            const auto b = map.expand(roots.eigenvectors().col(k));

            // Keep the CIS transition dipole and original state number.
            try
            {
                tr.energy = correction.compute(energies(k), b).correctedEnergy();
            }
            catch (const std::domain_error& error)
            {
                throw std::domain_error(std::string(error.what()) + " for CIS state " +
                    std::to_string(tr.upperState) + " (" + std::to_string(tr.getEnergyEV()) + " eV).");
            }
        }

        if (hf.terminate)
            throw std::runtime_error("CIS(D) calculation cancelled");

        std::stable_sort(
            spectrum.transitions.begin(),
            spectrum.transitions.end(),
            [](const auto& a, const auto& b)
            {
                return a.energy < b.energy;
            });

        return spectrum;
    }

    Eigen::MatrixXd RestrictedConfigurationIInteractionSingles::getSpinAdaptedSingletB()
    {
        return getSpinAdaptedB(SpinChannel::Singlet);
    }


    Eigen::MatrixXd RestrictedConfigurationIInteractionSingles::getSpinAdaptedTripletB()
    {
        return getSpinAdaptedB(SpinChannel::Triplet);
    }


    auto RestrictedConfigurationIInteractionSingles::coupling(
        const std::vector<std::pair<int,int>>& pairs, SpinChannel channel) const
    {
        if (!m_molecularEEintegrals || !m_spinOrbitalBasisIntegrals)
            throw std::logic_error("Call cis.Init() first");

        const auto& hf = *m_HartreeFock;
        const auto& C = hf.C;
        const int n = hf.numberOfOrbitals;

        if (hf.terminate || !hf.converged || !std::isfinite(hf.GetTotalEnergy()) ||
            C.rows() != n || C.cols() != n || !C.allFinite())
            throw std::logic_error("Invalid RHF reference for TDHF");

        if (numberOfSpinOrbitals != 2 * n ||
            numberOfOccupiedSpinOrbitals != 2 * static_cast<int>(hf.nrOccupiedLevels))
            throw std::logic_error("RHF dimensions changed. Repeat cis.Init()");

        auto& eri = *m_molecularEEintegrals;
        return CISOperator{ static_cast<Eigen::Index>(pairs.size()), hf.terminate,
            [&pairs, &eri, &C, channel](Eigen::Index q, Eigen::Index p) {
                const auto [i, a] = pairs[p];
                const auto [j, b] = pairs[q];

                // Chemist's notation. Both spin channels contain -(aj|bi).
                double value = -eri.getElectronElectron(a, j, b, i, C);
                if (channel == SpinChannel::Singlet)
                    value += 2. * eri.getElectronElectron(a, i, b, j, C);

                if (!std::isfinite(value))
                    throw std::runtime_error("Non-finite TDHF B matrix element");

                return value;
            } };
    }

    Eigen::MatrixXd RestrictedConfigurationIInteractionSingles::getSpinAdaptedB(SpinChannel channel)
    {
        const auto pairs = getSpatialExcitations();
        return coupling(pairs,channel).matrix();
    }

    RestrictedConfigurationIInteractionSingles::TDHFModes RestrictedConfigurationIInteractionSingles::solveSymmetricTDHF(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B)
    {
        if (A.rows() != A.cols() || B.rows() != A.rows() || B.cols() != A.cols())
            throw std::invalid_argument("TDHF requires matching square A and B matrices");
        if (A.rows() == 0)
            return {};

        if (!A.allFinite() || !B.allFinite() || !A.isApprox(A.transpose()) || !B.isApprox(B.transpose()))
            throw std::invalid_argument("TDHF requires finite symmetric A and B matrices");

        const Eigen::MatrixXd minus = A - B;
        const Eigen::MatrixXd plus = A + B;
        if (!minus.allFinite() || !plus.allFinite())
            throw std::runtime_error("Non-finite TDHF stability matrix");

        // Step 1. Diagonalize A - B before taking its square root or inverse.
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> esMinus(minus);
        if (esMinus.info() != Eigen::Success || !esMinus.eigenvalues().allFinite() ||
            !esMinus.eigenvectors().allFinite())
            throw std::runtime_error("TDHF diagonalization of A - B failed");

        const auto& d = esMinus.eigenvalues();
        if (d.minCoeff() <= 1e-12)  // hartree
            throw std::runtime_error("TDHF A - B is unstable or nearly singular");

        const auto& U = esMinus.eigenvectors();
        // For one-electron references B vanishes exactly. Squaring A
        // loses accuracy at the low end of a wide spectrum, including
        // inside the projected Davidson solve. Here X = U and Y = 0.
        if (B.isZero(0.)) {
            if (d.minCoeff() <= 1.e-6)
                throw std::runtime_error("Check TDHF A + B stability or near-zero frequencies");
            return {d, U, U};
        }
        const Eigen::VectorXd rootD = d.cwiseSqrt();
        const Eigen::MatrixXd R = U * rootD.asDiagonal() * U.transpose();

        // Step 2. R is invertible, so M is positive definite exactly when A + B is.
        const Eigen::MatrixXd M = R * plus * R;
        if (!M.allFinite())
            throw std::runtime_error("Non-finite symmetric TDHF reduction");

        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> esM(M);
        if (esM.info() != Eigen::Success || !esM.eigenvalues().allFinite() || !esM.eigenvectors().allFinite())
            throw std::runtime_error("Symmetric TDHF diagonalization failed");
        if (esM.eigenvalues().minCoeff() <= 1e-12)  // hartree squared
            throw std::runtime_error("Check TDHF A + B stability or near-zero frequencies");

        // Step 3. Scale each column independently to give (X+Y)^T (X-Y) = I.
        TDHFModes modes;
        modes.energies = esM.eigenvalues().cwiseSqrt();
        const Eigen::VectorXd rootOmega = modes.energies.cwiseSqrt();
        const auto& T = esM.eigenvectors();
        const Eigen::MatrixXd invR = U * rootD.cwiseInverse().asDiagonal() * U.transpose();

        modes.xPlusY = R * T * rootOmega.cwiseInverse().asDiagonal();
        modes.xMinusY = invR * T * rootOmega.asDiagonal();
        if (!modes.xPlusY.allFinite() || !modes.xMinusY.allFinite())
            throw std::runtime_error("Non-finite TDHF amplitudes");

        return modes;
    }


    Spectral::ElectronicSpectrum RestrictedConfigurationIInteractionSingles::getSingletTDHFSpectrum(Spectral::ExcitationLimits limits)
    {
        limits.validate();
        if (m_HartreeFock && m_HartreeFock->terminate)
            throw std::runtime_error("TDHF calculation cancelled");
        // The B operator checks Init(), RHF convergence, dimensions and occupations.
        const auto pairs = getSpatialExcitations();
        const auto b = coupling(pairs,SpinChannel::Singlet);
        const auto a = spinAdaptedHamiltonian(pairs, SpinChannel::Singlet);
        Spectral::ElectronicSpectrum spectrum;
        spectrum.reference = Spectral::ElectronicSpectrum::captureReference(*m_HartreeFock);
        if (!a.size) return spectrum;

        auto selection = TDHF::selected({a.size,a.cancel,a.element,b.element},limits);
        spectrum.cisAlgorithm = selection ? Spectral::CISAlgorithm::Davidson : Spectral::CISAlgorithm::Dense;
        if (selection) limits.cutoffEV = selection->cutoffEV;
        const auto modes = selection ? std::move(selection->modes) : solveSymmetricTDHF(a.matrix(),b.matrix());
        if (m_HartreeFock->terminate) throw std::runtime_error("TDHF calculation cancelled");
        const auto ov = getOccupiedVirtualPositionMatrix();
        appendSingletTransitions(spectrum, ov, modes.energies, modes.xPlusY, limits);

        return spectrum;
    }
}

