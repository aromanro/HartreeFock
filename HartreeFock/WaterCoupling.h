#pragma once
#include "WaterRotation.h"

// Internal interface between the harmonic-product operators and the
// contracted, J-dependent water solver.
namespace HartreeFock::water {
    struct Operators {
        Eigen::MatrixXd A,B,C,AB, coriolis;
        Eigen::MatrixXd muA,muB;
    };

    Operators project(const NormalModes&,const AnharmonicField&,const AnharmonicSpectrum&,
        const std::array<Eigen::Matrix3d,3>& inertia,const WaterCoupling&,const std::atomic_bool*);

    // One vector per upper parent, populated only for the low bands from
    // the ground state. Weights include spin, M and rotational population.
    using Contours=std::array<std::vector<RotationalLine>,5>;
    Contours coupledBands(const Operators&,const AnharmonicSpectrum&,const std::vector<bool>& odd,
        double kT,std::optional<int> last,const WaterCoupling&,const std::atomic_bool*);
}
