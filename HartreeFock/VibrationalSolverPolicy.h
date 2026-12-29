#pragma once

#include "Anharmonic.h"
#include <algorithm>

namespace HartreeFock {
    // Minimum dimensions for a partial Davidson-Liu solve. See the Release
    // calibration in tests/dl_benchmark. Above the existing dense limits
    // there is only one possible solver. Callers still validate workspaces.
    constexpr int automaticVCIThreshold(int levels)
    {
        if (levels <= 0) return 0; // zero requests a complete spectrum
        // Fit to requested levels including ground. The timed calls also
        // computed a guard root. Round up to blocks of 16 product states.
        const auto n = (16 + 11LL*levels + 15) / 16 * 16;
        return static_cast<int>((std::clamp)(n,64LL,maxAnharmonicStates+1LL));
    }

    constexpr int automaticRadialThreshold(int levels, bool probe = false)
    {
        if (levels <= 0) return 0;
        // DVR dimensions omit the two fixed endpoints. IR diagnostics
        // request two additional levels but reuse the previous J shell.
        // The two series use the same grid rule throughout a rotation band.
        struct Point { int levels, single, diagnostics; };
        constexpr Point points[] = {
            {1,112,144}, {2,144,160}, {3,168,184}, {5,208,224}, {8,304,304},
            {10,352,352}, {12,400,400}, {16,448,448}, {20,576,576}, {32,736,736},
            {48,928,928}, {64,1216,1216}, {80,1408,1408}, {96,1600,1600}
        };
        int last = 0, start = 0;
        for (auto point : points) {
            const int end = probe ? point.diagnostics : point.single;
            if (levels <= point.levels)
                return start + (end-start)*(levels-last)/(point.levels-last);
            start = end;
            last = point.levels;
        }
        return static_cast<int>((std::min)(maxDenseRadialPoints+1LL,start+12LL*(levels-last)));
    }

    constexpr Spectral::CISAlgorithm selectVCIAlgorithm(int size, int levels, Spectral::CISAlgorithm request)
    {
        using Spectral::CISAlgorithm;
        if (levels <= 0 || levels >= size) return CISAlgorithm::Dense;
        if (request != CISAlgorithm::Automatic) return request;
        return size >= automaticVCIThreshold(levels) ? CISAlgorithm::Davidson : CISAlgorithm::Dense;
    }

    constexpr Spectral::CISAlgorithm selectRadialAlgorithm(int interior, int levels,
        Spectral::CISAlgorithm request, bool probe = false)
    {
        using Spectral::CISAlgorithm;
        if (levels <= 0 || levels >= interior) return CISAlgorithm::Dense;
        if (request != CISAlgorithm::Automatic) return request;
        return interior >= automaticRadialThreshold(levels,probe) ? CISAlgorithm::Davidson : CISAlgorithm::Dense;
    }
}
