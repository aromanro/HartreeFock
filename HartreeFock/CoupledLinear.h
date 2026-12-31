#pragma once

#include "CoupledRotation.h"
#include "IsotopicField.h"
#include "LinearRovibrational.h"

namespace HartreeFock {
    // Field-free linear triatomic, all four modes. Project out small
    // numerical violations of axial symmetry without reversing the
    // molecular axis or identifying the ends. Preserve mode ordering.
    IsotopicField SymmetrizeAxialTriatomic(const NormalModes&,const AnharmonicField&);

    // Contract the linear Watson Hamiltonian onto VCI parents. For a
    // triatomic, the bend must be an axially symmetric pair. Equivalent
    // spin-zero ends select the even total exchange sector. The final
    // two spin weights apply to even and odd J of a diatomic.
    std::vector<LinearRovibrationalLine> CoupledLinearBands(
        const NormalModes&,const AnharmonicField&,const AnharmonicSpectrum&,
        const Eigen::VectorXd& coordinatesBohr,double temperatureK,bool equivalentEnds,
        const CoupledRotation& options={},int maxLowerJ=-1,
        const std::atomic_bool* cancel=nullptr,double evenWeight=1.,double oddWeight=1.);

    namespace detail {
        // A projected radial Hamiltonian can use exact B(R) rather than
        // its normal-coordinate expansion. Emit just the 0 -> 1 band.
        std::vector<LinearRovibrationalLine> CoupledDiatomicBands(
            const Eigen::VectorXd& energiesCm,const Eigen::MatrixXd& Bcm,
            const Eigen::MatrixXd& mu,double temperatureK,int maxLowerJ,
            const std::atomic_bool* cancel=nullptr);
    }
}
