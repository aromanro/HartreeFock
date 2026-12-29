#pragma once
#include "CI.h"
#include "MRPT2Settings.h"
#include <array>

namespace HartreeFock {
    struct MRPT2Estimate {
        std::size_t patterns = 0, workspaceBytes = 0;
        PTBackend backend = PTBackend::Automatic;
    };
    struct MRPT2Class {
        std::size_t patterns = 0, retainedPatterns = 0, rawColumns = 0, retainedRank = 0;
        double sourceNormSquared = 0., discardedNormSquared = 0., correctionHartree = 0.;
        std::optional<double> closestDenominator;
    };
    struct MRPT2State {
        int parentColumn = 0, sectorRoot = 0, iterations = 0;
        ParentMethod origin = ParentMethod::CASCI;
        MRPT2Method method = MRPT2Method::StronglyContractedNEVPT2;
        PTBackend backend = PTBackend::Automatic;
        ShiftKind shift = ShiftKind::None;
        std::vector<int> frozenInactive;
        std::vector<double> parentWeights;
        double shiftHartree = 0., spinSquared = 0., parentHartree = 0.;
        double correctionHartree = 0., totalHartree = 0.;
        double firstOrderNormSquared = 0., referenceWeight = 1., residual = 0.;
        double sourceNormSquared = 0., projectionError = 0., metricCutoff = 0.;
        double sourceThreshold = 0., metricAbsolute = 0., metricRelative = 0., linearTolerance = 0.;
        bool intruder = false;
        std::optional<double> projectedHartree, hylleraasHartree, closestDenominator;
        std::optional<double> closestCoupling; // absolute projection onto that eigenmode
        double largestAmplitude = 0.; // absolute, in the retained orthonormal basis
        std::size_t rawColumns = 0, retainedRank = 0, peakEstimatedBytes = 0;
        std::size_t candidateRows = 0;
        double transformSeconds = 0., sourceSeconds = 0., solveSeconds = 0.;
        // A..H in guide order. CASPT2 class contributions are projected energies.
        std::array<MRPT2Class,8> classes{};
    };

    MRPT2Estimate EstimateMRPT2(const ActiveSpace&, const MRPT2Options& = {});
    std::vector<MRPT2State> CalculateMRPT2(const HartreeFockAlgorithm&, const CIResult&,
        ParentMethod, const std::vector<double>& parentWeights, const MRPT2Options& = {});
}
