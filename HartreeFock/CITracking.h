#pragma once

#include "CI.h"

namespace Systems { class Molecule; }

namespace HartreeFock {
    // The AO ordering on each side is the same as in its own QuantumMatrix.
    // The two geometries may have distinct basis sets and shell identifiers.
    Eigen::MatrixXd CICrossOverlap(const Systems::Molecule& left, const Systems::Molecule& right,
        const std::atomic_bool* cancel = nullptr);

    // Project the whole frame onto the new basis and restore orthonormality
    // by the polar factor. Intended for consecutive points of the same scan.
    Eigen::MatrixXd TransportCIOrbitals(const Eigen::MatrixXd& previousOrbitalsAO,
        const Eigen::MatrixXd& currentOrbitalsAO, const Eigen::MatrixXd& crossAO);

    struct CIStateMatch {
        Eigen::MatrixXd overlaps;        // signed <old i | new j>
        std::vector<int> current;        // assigned new column for each old state
        std::vector<bool> ambiguous;     // nearby competing overlaps or lost character
        double activeOverlap = 1.;       // smallest singular values in each subspace
        double inactiveOverlap = 1.;
        std::size_t workspaceEstimate = 0;
    };

    // Assign same-spin states jointly. The previous result may contain fewer
    // roots than the current one. Keep energy order separate from this mapping.
    CIStateMatch MatchCIStates(const CIResult& previous, const CIResult& current,
        const Eigen::MatrixXd& crossAO, const std::atomic_bool* cancel = nullptr,
        std::size_t workspaceBytes = 0);

    // Smallest principal overlap for corresponding equally weighted subspaces.
    // A one-state block gives the absolute wavefunction overlap. A zero-weight
    // root need not be tracked. The columns remain in adiabatic energy order.
    double CIEnsembleOverlap(const Eigen::MatrixXd& overlaps, const Eigen::VectorXd& weights);

    // Apply real phase choices to vectors and all retained transition moments.
    // This leaves energies and their column ordering unchanged.
    void AlignCIPhases(CIResult& current, const CIStateMatch& match);
}
