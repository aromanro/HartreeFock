#pragma once
#include "Anharmonic.h"
#include "SurfaceJobs.h"

namespace HartreeFock {
    // All-mode VCI, with a signed Cartesian dipole about the center
    // of mass in atomic units. State count includes the ground state.
    struct CoupledRotation {
        Eigen::Vector3d permanentDipole=Eigen::Vector3d::Zero();
        int states=40, inertiaOrder=8, jobs=0;
        PropertyProgress progress;
        bool coriolis=true; // diagnostic switch for the J-dependent cross term
    };

    // Nonlinear tops. Labels refer to VCI transitions and equilibrium
    // rotor parents for the collision model. The two spin weights refer
    // to total spatial parity under a detected single C2 exchange.
    // groundCm optionally returns ground-parent terms through the last
    // lower J, indexed by J*J+sublevel, relative to the J=0 ground state.
    std::vector<RotationalLine> CoupledTopBands(const NormalModes&,const AnharmonicField&,
        const AnharmonicSpectrum&,const Eigen::VectorXd& coordinatesBohr,double temperatureK,
        const CoupledRotation&,const std::atomic_bool* cancel=nullptr,
        double evenSpinWeight=1.,double oddSpinWeight=1.,IRIntensityUnit unit=IRIntensityUnit::Relative,
        std::optional<int> maxLowerJ={},Eigen::VectorXd* groundCm=nullptr);

    namespace detail {
        // B_ab J_a J_b + i J_a sum_b {B_ab,L_b}, L_b=i*pi_b.
        // L and mu use lab components projected onto the principal axes.
        // Multiply the cross term by det(axes) in a right-handed rotor.
        struct RotationOperators {
            std::array<std::array<Eigen::MatrixXd,3>,3> B;
            std::array<Eigen::MatrixXd,3> coriolis,mu;
        };
        RotationOperators ProjectRotation(const NormalModes&,const AnharmonicField&,
            const AnharmonicSpectrum&,const Eigen::VectorXd& coordinatesBohr,
            const CoupledRotation&,const std::atomic_bool* cancel=nullptr);

        // Use the same axis for the optical, parent and collision bases.
        inline int topAxis(const NormalModes& m) {
            if (m.rotor==Rotor::Asymmetric && m.exchangeAxis>=0 && m.exchangeAxis<3) return m.exchangeAxis;
            return m.rotor==Rotor::Oblate ? 2 : 0;
        }

        // K components in the phases and labels of MultipoleLadder.
        Eigen::MatrixXd RotorParents(const Eigen::Vector3d& orderedConstants,int j,int axis);
        // Orient a degenerate subspace against fixed physical coordinates.
        Eigen::MatrixXd columnFrame(Eigen::MatrixXd projections);
    }
}
