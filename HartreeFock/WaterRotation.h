#pragma once

#include "Anharmonic.h"

namespace HartreeFock {
    // Neutral, field-free, bent H2-16O with two equivalent protons.
    bool SupportsWaterRotation(const Systems::Molecule& molecule,
        const Eigen::VectorXd& massesU = {});

    // Columns contain A, B and C (cm^-1) in the equilibrium principal
    // frame for each VCI level. Average the inverse Eckart inertia through
    // second order in the dimensionless normal coordinates. This excludes
    // centrifugal distortion and off-diagonal rotational Coriolis coupling.
    Eigen::MatrixXd WaterRotationalConstants(const NormalModes& modes,
        const AnharmonicField& field, const AnharmonicSpectrum& spectrum,
        const Eigen::VectorXd& coordinatesBohr);

    // Contract the rotational Hamiltonian onto low-lying VCI states.
    // The permanent dipole must be signed, in the same frame and atomic
    // units as the dipole derivatives. Omit this option for the original
    // independent asymmetric tops.
    struct WaterCoupling {
        Eigen::Vector3d permanentDipole=Eigen::Vector3d::Zero();
        int states=40;
        // Last coupled lower J, or -1 for a temperature-dependent limit.
        // All three branches from one lower J use the same model at both ends.
        int maxJ=-1;
        int inertiaOrder=8; // even expansion degree, 2 through 8
        int jobs=0;
        PropertyProgress progress;

        int lowerJLimit(double temperatureK,const NormalModes& modes) const;
    };

    // Split the thermal VCI bands of ordinary water. Supply the optimized
    // coordinates for state-dependent rotational constants. A weak tail
    // totaling at most 1e-8 of the VCI area uses the equilibrium rotor.
    // Omit coordinates for the fully rigid control. mode indexes
    // spectrum.lines. exchangeParity refers to the lower rotational state.
    //
    // The automatic J setting also trims weak tails with a combined budget
    // of 1e-9 of the VCI area. An explicit J retains every rotor component
    // at that cutoff. Independent rotor bands preserve the VCI area.
    // With coupling the ground to first four excited levels instead use
    // absolute transition moments between the mixed eigenstates.
    std::vector<RotationalLine> WaterRovibrationalBands(const NormalModes& modes,
        const AnharmonicField& field, const AnharmonicSpectrum& spectrum,
        double temperatureK, const std::atomic_bool* cancel = nullptr,
        IRIntensityUnit unit = IRIntensityUnit::Relative,
        std::optional<int> maxLowerJ = {}, const Eigen::VectorXd& coordinatesBohr = {},
        const std::optional<WaterCoupling>& coupling = {});
}
