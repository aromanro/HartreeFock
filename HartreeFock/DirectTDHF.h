#pragma once

#include "DipoleResponse.h"

namespace Spectral {
    // Dense TDHF reduction performed once per reference. Each subsequent
    // frequency uses a tridiagonal solve and needs no excited-state vectors.
    class DirectTDHF {
    public:
        explicit DirectTDHF(HartreeFock::HartreeFockAlgorithm& hf);

        // Stable symmetric TDHF blocks with one row per excitation. The
        // n-by-3 dipole matrix includes the RHF singlet factor sqrt(2).
        DirectTDHF(Eigen::MatrixXd A, Eigen::MatrixXd B, Eigen::MatrixXd dipole);

        DipoleResponse evaluate(double energyHartree = 0., double dampingHartree = 0.,
            const std::atomic_bool* cancel = nullptr) const;
        // Three complex diagonals and three right-hand sides per frequency.
        double frequencyWorkspaceBytes() const { return 6.*sizeof(std::complex<double>)*moments.rows(); }
    private:
        void reduce(Eigen::MatrixXd A, Eigen::MatrixXd B, const Eigen::MatrixXd& dipole,
            const std::atomic_bool* cancel);
        Eigen::VectorXd off;
        Eigen::MatrixXd moments, projection;
    };
}
