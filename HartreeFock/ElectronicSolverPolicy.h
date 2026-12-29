#pragma once
#include <algorithm>
#include <array>
#include <limits>

namespace HartreeFock {
    // The operator being applied determines the cost of each iteration.
    // Consumers of the same operator (e.g. CIS and CIS(D)) share a policy.
    enum class ElectronicBlock { Singlet, Triplet, UCIS, TDHF, UTDHF, RestrictedSeed, UnrestrictedSeed };

    // Guided Delta-SCF and NOCI need a guard root to detect a split
    // cluster. Atomic symmetry also needs room for a complete P triplet.
    constexpr int cisGuessWindow(int highestRoot, bool atomicSymmetry)
    {
        if (highestRoot <= 0) return 0;
        const int room = (std::numeric_limits<int>::max)() - highestRoot;
        return highestRoot + (std::min)(atomicSymmetry ? 3 : 1, room);
    }

    // Soft memory thresholds for a partial solve. Allow four N x N
    // double arrays for CIS or thirteen for the two response blocks,
    // decompositions, amplitudes and temporaries (about 2 GiB / 384 MiB).
    constexpr int denseCISLimit = sizeof(void*) == 8 ? 8192 : 3584;
    constexpr int denseResponseLimit = sizeof(void*) == 8 ? 4480 : 1920;

    // Calibrated on the Release sweeps in tests/dl_benchmark. Count the
    // actual search window, including guard roots, on every expansion.
    // Return the first eligible dimension, or zero for a dense-only request.
    // The spectrum dialog uses this same value before the SCF space is known.
    constexpr long long automaticDavidsonThreshold(ElectronicBlock block, int roots)
    {
        if (roots <= 0) return 0;
        // The crossover isn't linear in k. Use the measured ranges for
        // 1..5 roots, then extrapolate until dense storage dominates.
        const auto crossover = [=](const std::array<int,5>& start, int extra, int limit) {
            const auto time = roots <= 5 ? start[roots-1] : start.back() + (roots - 5LL) * extra;
            return (std::max)(8LL * roots, (std::min<long long>)(limit, time));
        };
        switch (block) {
        case ElectronicBlock::Singlet: return crossover({1024,1984,2688,3456,5120},1024,denseCISLimit);
        case ElectronicBlock::Triplet: return crossover({576,768,960,1152,1344},192,denseCISLimit);
        case ElectronicBlock::UCIS: return crossover({1152,1408,1664,1728,2176},256,denseCISLimit);
        case ElectronicBlock::TDHF: return crossover({2048,2048,2304,2688,4480},640,denseResponseLimit);
        case ElectronicBlock::UTDHF: return crossover({1728,1728,1728,1728,2432},160,denseResponseLimit);
        // EOM seeds use the CC integral accessor. RHF has no reliable
        // iterative advantage within the CC workspace limit.
        case ElectronicBlock::RestrictedSeed: return 0;
        case ElectronicBlock::UnrestrictedSeed:
            return roots <= 5 ? roots * (roots <= 2 ? 112 : 144) : 0;
        }
        return 0;
    }

    constexpr bool automaticDavidson(ElectronicBlock block, int n, int roots)
    {
        const auto threshold = automaticDavidsonThreshold(block,roots);
        return threshold && n >= threshold;
    }
}
