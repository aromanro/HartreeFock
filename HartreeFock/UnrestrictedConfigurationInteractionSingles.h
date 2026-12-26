#pragma once

#include "UnrestrictedHartreeFock.h"
#include "ElectronicSpectrum.h"
#include "IntegralsRepository.h"

#include <vector>

namespace HartreeFock {

    class UnrestrictedConfigurationInteractionSingles
    {
    public:
        enum class Spin
        {
            Alpha,
            Beta
        };

        struct Excitation
        {
            Spin spin;
            int i;
            int a;
        };

        class MOIntegrals
        {
        public:
            explicit MOIntegrals(const UnrestrictedHartreeFock& hf);

            double get(Spin left, int p, int q, Spin right, int r, int s);

        private:
            using Repository = GaussianIntegrals::MolecularOrbitalsIntegralsRepository;

            const UnrestrictedHartreeFock& m_HartreeFock;

            Repository aa;
            Repository bb;
            Repository ab;
        };

        explicit UnrestrictedConfigurationInteractionSingles(const UnrestrictedHartreeFock& hf);

        std::vector<Excitation> getExcitations() const;

        double getGroundStateSpinSquared() const;

        Eigen::MatrixXd getUCISMatrix() const;

        struct UTDHFBlocks
        {
            Eigen::MatrixXd A;
            Eigen::MatrixXd B;
        };

        UTDHFBlocks getUTDHFBlocks() const;

        Eigen::MatrixXd getOccupiedVirtualPositionMatrix() const;

        // Optional spinSquared contains all UCIS roots, including
        // skipped zero modes. Index using transition.upperState - 1.
        Spectral::ElectronicSpectrum getUCISSpectrum(Eigen::VectorXd* spinSquared = nullptr) const;

        Spectral::ElectronicSpectrum getUTDHFSpectrum() const;

    private:
        Eigen::MatrixXd getAlphaBetaOverlap() const;
        Eigen::MatrixXd buildA(const std::vector<Excitation>& excitations, MOIntegrals& eri) const;
        Eigen::MatrixXd buildB(const std::vector<Excitation>& excitations, MOIntegrals& eri) const;
        Eigen::VectorXd buildUCISSpinSquared(const Spectral::SpectrumReference& ref, const Eigen::MatrixXd& X) const;

        const UnrestrictedHartreeFock& m_HartreeFock;
    };

}
