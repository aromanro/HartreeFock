#pragma once

#include "Anharmonic.h"

namespace HartreeFock {
    // Linear triatomic, with the two bends followed by the two stretches.
    // The molecular axis m.axes.col(0) points from atom 0 to atom 2. Both
    // equilibrium bonds have equal length, even after isotope substitution.
    // For equivalent ends the symmetric stretch comes first.
    struct LinearRovibrationalConstants {
        double equilibriumB = 0., distortionD = 0., doublingQ = 0.; // cm^-1
        Eigen::Vector4d alpha = Eigen::Vector4d::Zero(); // B_v = B_e - sum alpha_i (<n_i> + 1/2)
    };
    LinearRovibrationalConstants LinearRotorConstants(const NormalModes&, const AnharmonicField&);

    struct LinearRovibrationalLine {
        int lower, upper; // level indices, symmetry-resolved within exact degeneracies
        int lowerJ, upperJ, lowerL, upperL; // absolute vibrational angular momenta
        double wavenumberCm, weight; // same integrated units as AnharmonicLine
        int lowerParity, upperParity; // e = +1, f = -1
        // Relative optical sign along the same branch and e/f ladder.
        // Coupled eigenstates are phased against their VCI parents.
        int phase = 1;
    };

    // Supply the complete four-mode VCI field and its spectrum at the
    // same temperature. True selects two equivalent spin-zero terminal
    // nuclei. False treats the ends as distinguishable. -1 selects J
    // thermally. Each vibrational band's total net absorption is preserved.
    std::vector<LinearRovibrationalLine> LinearRovibrationalBands(
        const NormalModes&, const AnharmonicField&, const AnharmonicSpectrum&,
        double temperatureK, bool equivalentEnds = true, int maxLowerJ = -1);
}
