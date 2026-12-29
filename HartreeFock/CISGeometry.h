#pragma once
#include "HartreeFockEigenABI.h"
#include "ElectronicSpectrum.h"
#include "Molecule.h"

namespace HartreeFock {
    class RestrictedHartreeFock;
    struct CISGeometry {
        double gapHartree = 0.;
        Eigen::Vector3d transitionDipole = Eigen::Vector3d::Zero();
        double overlap = 1.;
        int root = 0;
        Systems::Molecule molecule;
        Eigen::MatrixXd orbitals, amplitudes; // occupied-by-virtual
        Spectral::CISAlgorithm cisAlgorithm = Spectral::CISAlgorithm::Automatic;
    };
    CISGeometry EvaluateCISGeometry(const RestrictedHartreeFock&, int root, const CISGeometry* accepted = nullptr,
        Spectral::CISAlgorithm algorithm = Spectral::CISAlgorithm::Automatic);
    Eigen::VectorXd AnalyticalCIS(const RestrictedHartreeFock&, const CISGeometry&);
}
