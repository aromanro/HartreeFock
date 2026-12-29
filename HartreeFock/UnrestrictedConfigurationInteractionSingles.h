#pragma once

#include "UnrestrictedHartreeFock.h"
#include "ElectronicSpectrum.h"
#include "IntegralsRepository.h"
#include "SpinOrbital.h"
#include "MOIntegrals.h"

#include <vector>

namespace HartreeFock {

    struct CISRoots;

    class UnrestrictedConfigurationInteractionSingles
    {
    public:
        using Spin = HartreeFock::Spin;
        using MOIntegrals = HartreeFock::MOIntegrals;

        struct Excitation
        {
            Spin spin;
            int i;
            int a;
        };

        explicit UnrestrictedConfigurationInteractionSingles(const UnrestrictedHartreeFock& hf);

        std::vector<Excitation> getExcitations() const;

        double getGroundStateSpinSquared() const;

        Eigen::MatrixXd getUCISMatrix() const;
        CISRoots unrestrictedRoots(Spectral::ExcitationLimits limits) const;

        struct UTDHFBlocks
        {
            Eigen::MatrixXd A;
            Eigen::MatrixXd B;
        };

        UTDHFBlocks getUTDHFBlocks() const;

        // Project the same uncoupled, dipole-inactive null space out of the
        // eigenvalue problem and the driven response equations.
        static Eigen::Index removeDarkZeroModes(Eigen::MatrixXd& A, Eigen::MatrixXd& B, Eigen::MatrixXd& ov);

        Eigen::MatrixXd getOccupiedVirtualPositionMatrix() const;

        // Limits count positive roots, including dark states. Optional spinSquared
        // still covers all UCIS roots, including zero modes, indexed by upperState - 1.
        Spectral::ElectronicSpectrum getUCISSpectrum(Eigen::VectorXd* spinSquared = nullptr,
            Spectral::ExcitationLimits limits = {}) const;

        // UCIS(D) changes energies only. Dipoles and spin refer to the parent UCIS roots.
        Spectral::ElectronicSpectrum getUCISDSpectrum(Eigen::VectorXd* spinSquared = nullptr, Spectral::ExcitationLimits limits = {}) const;
        double getUCISDEnergy(int root) const; // one positive parent root, including dark states

        Spectral::ElectronicSpectrum getUTDHFSpectrum(Spectral::ExcitationLimits limits = {}) const;

    private:
        Eigen::MatrixXd getAlphaBetaOverlap() const;
        auto hamiltonian(const std::vector<Excitation>& excitations, MOIntegrals& eri) const;
        auto coupling(const std::vector<Excitation>& excitations, MOIntegrals& eri) const;
        Eigen::MatrixXd buildA(const std::vector<Excitation>& excitations, MOIntegrals& eri) const;
        Eigen::MatrixXd buildB(const std::vector<Excitation>& excitations, MOIntegrals& eri) const;
        Eigen::VectorXd buildUCISSpinSquared(const Spectral::SpectrumReference& ref, const Eigen::MatrixXd& X) const;
        Spectral::ElectronicSpectrum buildUCISSpectrum(bool withDoubles, Eigen::VectorXd* spinSquared, Spectral::ExcitationLimits limits, bool lastParentOnly = false) const;

        const UnrestrictedHartreeFock& m_HartreeFock;
    };

}
