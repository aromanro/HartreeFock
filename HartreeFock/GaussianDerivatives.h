#pragma once
#include "HartreeFockEigenABI.h"
#include "IntegralsRepository.h"

namespace HartreeFock::Deriv {
    // All coordinates are nuclear Cartesian components in atom-major order.
    struct Integral {
        double value = 0.;
        Eigen::VectorXd first;
        Eigen::MatrixXd second;
        Integral(int d, bool twice) : first(Eigen::VectorXd::Zero(d)) {
            if (twice) second = Eigen::MatrixXd::Zero(d,d);
        }
    };
    struct Pair {
        Integral overlap, core;
        Eigen::MatrixXd position; // 3 x 3N derivatives
        Pair(int d, bool twice) : overlap(d,twice), core(d,twice),
            position(Eigen::MatrixXd::Zero(3,d)) {}
    };

    // Worker-local workspace. AO indices always refer to the raw Cartesian
    // shells. The input molecule must remain alive and fixed.
    class BasisDerivatives {
    public:
        explicit BasisDerivatives(const Systems::Molecule&);
        // Positive unit Coulomb integral. Optional axes differentiate individual
        // basis centers at fixed operator origin, including coincident centers.
        double coulomb(int mu,int nu,int atom,int braAxis=-1,int ketAxis=-1);
        double laplacian(int mu,int nu); // <laplacian(mu)|laplacian(nu)>
        Pair pair(int mu,int nu,bool twice);
        Integral eri(int i,int j,int k,int l,bool twice);
        Integral repulsion(bool twice) const;
    private:
        const Systems::Molecule& mol;
        GaussianIntegrals::IntegralsRepository scratch;
        std::vector<const Orbitals::ContractedGaussianOrbital*> ao;
        int dimension;
    };
}
