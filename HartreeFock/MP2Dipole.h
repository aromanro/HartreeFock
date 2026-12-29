#pragma once

#include "HartreeFockEigenABI.h"

namespace HartreeFock {
    class HartreeFockAlgorithm;

    // Total permanent dipole (au) of a converged zero-field RHF or UHF
    // reference with MP2 correlation and orbital relaxation. The same
    // amplitudes also supply the correlation energy via GetMP2Energy().
    Eigen::Vector3d AnalyticalMP2Dipole(HartreeFockAlgorithm& hf);
}
