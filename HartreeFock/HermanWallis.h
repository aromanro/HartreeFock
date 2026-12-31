#pragma once
#include "Vibrations.h"

namespace HartreeFock::detail {
    // dB_ab/dQ_i in cm^-1 per mass-weighted Cartesian normal coordinate.
    std::vector<Eigen::Matrix3d> rotationGradients(const NormalModes&,const Eigen::VectorXd&);
    // Permute all three body indices to the rotor's quantization frame.
    bool prepareResponse(HermanWallis&,int axis);
    // First-order correction in the signed K bases, before rotor mixing.
    Eigen::MatrixXcd topResponse(const HermanWallis&,int j,int delta);
}
