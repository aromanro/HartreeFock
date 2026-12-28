#pragma once

#include "CCSpace.h"

namespace HartreeFock::EOM {

    // EE-EOM-CCSD(T)(a)*, Matthews and Stanton, JCP 145, 124102 (2016).
    // The Space must stay alive for the lifetime of the correction.
    struct Triples {
        Triples(const Space& s, const Eigen::VectorXd& t);

        // Solve the CCSD Jacobian at these amplitudes, adding the explicit
        // T3-dependent doubles/singles block (or its transpose) on every call.
        Eigen::VectorXd corrected;
        void addAction(Eigen::VectorXd& result, const Eigen::VectorXd& input, bool transpose) const;

        // The noniterative star correction to one relaxed excitation energy.
        double shift(double omega, const Eigen::VectorXd& left, const Eigen::VectorXd& right) const;

    private:
        const Space& space;
        Eigen::MatrixXd vvov, vooo;
    };
}
