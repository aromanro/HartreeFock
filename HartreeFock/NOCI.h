#pragma once

#include "DeltaSCF.h"
#include <array>
#include <vector>

namespace HartreeFock {

    struct NOCIOptions {
        // Positive one-based CIS/UCIS roots, including dark states.
        std::vector<int> cisRoots{ 1 };
        bool autoSpin = true;
        bool alpha = true;
        OccupationTracking tracking = OccupationTracking::IMOM;
        bool mixGround = true;
        double overlapTolerance = 1.e-8;
        Spectral::CISAlgorithm cisAlgorithm = Spectral::CISAlgorithm::Automatic;
    };

    struct NOCIResult {
        // Transitions omit unresolved gaps. upperState indexes the original
        // columns of coefficients and entries of energiesHartree.
        Spectral::ElectronicSpectrum spectrum;
        double spin = 0.; // S = |M_S| for every projected state
        double groundShiftHartree = 0.; // relative to the converged HF reference
        int discarded = 0; // redundant directions in the projected basis

        // Configuration 0 is the HF reference. The remaining rows follow the
        // requested order. Operators are raw matrix elements between projected,
        // unnormalized configurations. H is shifted by E_HF times the overlap.
        std::vector<RelaxedDeterminant> configurations;
        Eigen::MatrixXd overlap, shiftedHamiltonian;
        std::array<Eigen::MatrixXd, 3> electronicDipoles;

        // Columns are the mixed states in increasing energy order, starting at
        // the ground state. C^T S C = I. Individual coefficients are not weights.
        Eigen::MatrixXd coefficients;
        Eigen::VectorXd energiesHartree; // total energies
        Eigen::VectorXd overlapEigenvalues; // before truncation, normalized inputs
    };

    NOCIResult CalculateNOCI(const HartreeFockAlgorithm& hf, const NOCIOptions& options = {});

    // Library entry point for custom sets of manual and/or CIS-guided promotions.
    NOCIResult CalculateNOCIFromTargets(const HartreeFockAlgorithm& hf,
        const std::vector<DeltaSCFOptions>& targets, bool mixGround = true,
        double overlapTolerance = 1.e-8);

}
