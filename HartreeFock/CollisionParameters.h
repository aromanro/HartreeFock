#pragma once

#include "Molecule.h"
#include "SurfaceJobs.h"

namespace HartreeFock {
    enum class CollisionMomentMethod { RHF, MP2, Composite };
    struct CollisionMomentOptions {
        CollisionMomentMethod method=CollisionMomentMethod::RHF;
        // Composite adds CCSD(T) minus MP2 in this basis at fixed geometry.
        // Borrowed only for the duration of the synchronous calculation.
        const Chemistry::Basis* correctionBasis=nullptr;
        int jobs=0;
    };

    // Atomic units. Permanent moments in the lab axes about the center
    // of mass. Q_ij = sum_a q_a (3 r_ai r_aj - r_a^2 delta_ij) / 2.
    struct CollisionParameters {
        Eigen::Vector3d dipoleAu = Eigen::Vector3d::Zero();
        Eigen::Matrix3d quadrupoleAu = Eigen::Matrix3d::Zero();
        double alphaAu = 0.; // static isotropic TDHF polarizability
        Eigen::VectorXd excitationHartree, oscillatorStrength;
        CollisionMomentMethod momentMethod=CollisionMomentMethod::RHF;
        // Retain the uncorrected values for diagnostics in both correlated modes.
        Eigen::Vector3d mp2DipoleAu = Eigen::Vector3d::Zero();
        Eigen::Matrix3d mp2QuadrupoleAu = Eigen::Matrix3d::Zero();

        // Tr[alpha(i omega)] / 3 for real nonnegative omega.
        double alphaImaginaryAu(double omegaAu) const;
    };

    // Validate charge, spin, field, basis size and estimated workspace
    // before scheduling an expensive electronic calculation.
    void ValidateCollisionMolecule(const Systems::Molecule& molecule,
        const CollisionMomentOptions& options = {});

    // Neutral, field-free, closed-shell atom or molecule with dipole-active
    // virtual orbitals. Empty masses select the usual isotope of each atom.
    CollisionParameters CalculateCollisionParameters(const Systems::Molecule& molecule,
        const Eigen::VectorXd& massesU = {}, const std::atomic_bool* cancel = nullptr,
        const PropertyProgress& progress = {}, const CollisionMomentOptions& options = {});

    // Isotropic Casimir-Polder dispersion coefficient, in hartree bohr^6.
    double DispersionC6(const CollisionParameters& a, const CollisionParameters& b);
}
