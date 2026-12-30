#pragma once

#include "Anharmonic.h"

namespace HartreeFock {
    struct IsotopicField {
        NormalModes modes;
        AnharmonicField field;
    };

    // Reuse a neutral linear triatomic's Born-Oppenheimer surface at the
    // same equilibrium geometry. Supply all four rectilinear modes, the two
    // degenerate bends first, followed by stretches in frequency order.
    // Coordinates and dipoles are in the original Cartesian frame, in au.
    // The equilibrium dipole is required for polar molecules. The source
    // must be field free and stationary. Mass-dependent electronic energy
    // corrections and isotope abundances are outside this transformation.
    IsotopicField ReweightLinearTriatomic(const Eigen::VectorXd& coordinatesBohr,
        const NormalModes& reference, const AnharmonicField& field,
        const Eigen::VectorXd& massesU,
        const Eigen::Vector3d& dipoleAtEquilibrium = Eigen::Vector3d::Zero());

    // Project small numerical violations of D_infinity_h symmetry out of
    // a field obtained from Cartesian differences. Caller must establish
    // identical terminal atoms, charge neutrality and zero external field.
    // Requires both bends, symmetric stretch and antisymmetric stretch in
    // that order. The returned principal axis points from atom 0 to atom 2.
    IsotopicField SymmetrizeLinearTriatomic(const Eigen::VectorXd& coordinatesBohr,
        const NormalModes& reference, const AnharmonicField& field);
}
