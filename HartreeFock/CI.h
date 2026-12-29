#pragma once

#include "HartreeFockEigenABI.h"
#include "ElectronicSpectrum.h"
#include <atomic>
#include <cstddef>
#include <optional>
#include <memory>
#include <vector>

namespace HartreeFock {
    // All MO lists are zero-based. nAlpha and nBeta count active electrons.
    struct ActiveSpace {
        std::vector<int> inactive, active, external;
        int nAlpha = 0, nBeta = 0;
        std::vector<int> frozenOrbitals;
    };

    enum class CIAlgorithm { Automatic, Dense, Davidson };
    struct CIRequest {
        ActiveSpace space;
        int stateCount = 1; // maximum including the lowest state, zero requests all
        std::optional<int> twiceSpin;
        std::size_t workspaceBytes = 0; // zero uses the finite per-solve default
        double residualTolerance = 1.e-9;
        bool wantTransitionMoments = false;
        CIAlgorithm algorithm = CIAlgorithm::Automatic;
        int maxSubspace = 0, maxIterations = 200;
        bool selective = true;
    };

    // Ordered spatial pairs (p*K+q,r*K+s) in chemists' notation.
    struct CIIntegrals {
        double core = 0.; // nuclear repulsion and inactive energy included
        Eigen::MatrixXd h, eri;
    };

    struct CIResult {
        ActiveSpace space;
        Eigen::MatrixXd orbitalsAO, coefficients; // CI rows A + Dalpha * B
        Eigen::VectorXd totalHartree, spinSquared, residualNorm;
        std::vector<int> sectorRoot;
        Spectral::ElectronicSpectrum spectrum;
        Eigen::MatrixXd naturalOccupations; // active occupations, one column per state
        double objective = 0., gradientNorm = 0.;
        int iterations = 0, acceptedSteps = 0, rejectedSteps = 0;
        std::vector<double> objectiveHistory;
        int products = 0, restarts = 0;
        std::size_t workspaceEstimate = 0;
        // In-memory provenance for post-CAS methods, without retaining past AO tables on scans.
        std::weak_ptr<const double> aoIntegrals;
        std::size_t aoSignature = 0;
        double orbitalTolerance = 0.;
        std::vector<double> optimizedWeights;
    };

    struct CIDensity {
        Eigen::MatrixXd one, pair; // creation index first, pair indices as in CIIntegrals
    };

    std::size_t CIDimension(int k, int nAlpha, int nBeta);
    std::vector<std::vector<int>> CIStrings(int k, int n);
    void ValidateActiveSpace(const ActiveSpace& space, int m, int nAlphaTotal, int nBetaTotal);
    std::size_t CIWorkspaceLimit(const CIRequest& request);

    CIResult SolveCI(const CIIntegrals&, const CIRequest&, const std::atomic_bool* cancel = nullptr);
    CIResult CalculateFCI(const HartreeFockAlgorithm&, const CIRequest& = {});
    CIResult CalculateCASCI(const HartreeFockAlgorithm&, const CIRequest&,
        const Eigen::MatrixXd& orbitalsAO = {});
    CIDensity ComputeCIDensity(const CIResult&, int bra, int ket, bool two = false,
        const std::atomic_bool* cancel = nullptr);
    Spectral::ElectronicTransition CITransition(const HartreeFockAlgorithm&, const CIResult&,
        int lower, int upper);
}
