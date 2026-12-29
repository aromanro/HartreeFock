#pragma once
#include <cstddef>
#include <vector>

namespace HartreeFock {
    enum class MRPT2Method { None, StronglyContractedNEVPT2, SingleStateCASPT2, PartiallyContractedNEVPT2 };
    enum class ShiftKind { None, Real, SpectralImaginary };
    enum class ParentMethod { CASCI, CASSCF };
    enum class PTBackend { Automatic, Reference, Streamed };

    struct MRPT2Options {
        MRPT2Method method = MRPT2Method::StronglyContractedNEVPT2;
        std::vector<int> parentColumns{0}; // columns after spin filtering
        std::vector<int> frozenInactive;  // zero-based global MOs, independent of fixed CASSCF orbitals
        ShiftKind shift = ShiftKind::None;
        double shiftHartree = 0., ipeaHartree = 0.;
        double metricRelative = 1.e-10, metricAbsolute = 1.e-12;
        double linearTolerance = 1.e-9, sourceThreshold = 1.e-14; // squared source norm in Eh^2
        std::size_t workspaceBytes = 0;
        PTBackend backend = PTBackend::Automatic;
        int maxIterations = 500;
    };
}
