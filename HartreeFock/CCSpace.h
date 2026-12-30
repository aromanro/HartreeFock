#pragma once

#include "HartreeFockEigenABI.h"
#include <array>
#include <atomic>
#include <vector>

namespace HartreeFock {
    class RestrictedHartreeFock;
    class UnrestrictedHartreeFock;
    class SpinOrbitalSpace;
    class MOIntegrals;
}

namespace HartreeFock::EOM {

    // One representative per spin-conserving Slater determinant. Occupied
    // and virtual indices are local to their blocks, except in g, eps and alpha.
    struct Excitation {
        int i, a, j = -1, b = -1;
    };

    class Space {
    public:
        explicit Space(RestrictedHartreeFock& hf);
        Space(RestrictedHartreeFock& hf, unsigned workspaceMiB);
        explicit Space(UnrestrictedHartreeFock& hf);

        int o = 0, v = 0;
        bool restricted = false;
        int singles = 0;
        std::vector<Excitation> states;
        Eigen::VectorXd gaps;
        std::array<Eigen::MatrixXd, 3> dipole;

        int size() const { return static_cast<int>(states.size()); }
        bool useSpinBlocks() const { return restricted && o*v>=256; }
        int alpha(int p) const { return spins[p]; }
        double eps(int p) const { return energies[p]; }
        void check() const;

        // Signed one-based indices. Zero denotes a vanishing component.
        int single(int i, int a) const { return singlesMap[i * v + a]; }
        int twice(int i, int j, int a, int b) const {
            return doublesMap[((i * o + j) * v + a) * v + b];
        }

        double g(int p, int q, int r, int s) const {
            const int sector = alpha(p) + alpha(q);
            if (p == q || r == s || sector != alpha(r) + alpha(s)) return 0.;
            const int x = pairs[p * (o + v) + q], y = pairs[r * (o + v) + s];
            const size_t a = std::abs(x) - 1, b = std::abs(y) - 1;
            const size_t k = a >= b ? a * (a + 1) / 2 + b : b * (b + 1) / 2 + a;
            const double value = eri[sector][k];
            return (x < 0) == (y < 0) ? value : -value;
        }

    private:
        void initialize(const SpinOrbitalSpace& orbitals, MOIntegrals& integrals,
            const Eigen::MatrixXd& up, const Eigen::MatrixXd& down, const Eigen::MatrixXd* const axes[],
            unsigned workspaceMiB = 2048);
        const std::atomic_bool& stop;
        std::vector<int> spins, pairs, singlesMap, doublesMap;
        std::vector<double> energies;
        std::array<std::vector<double>, 3> eri;
    };

}
