#pragma once

#include "CIDetail.h"

namespace HartreeFock::CI {
    // Both arguments are borrowed for the lifetime of one fixed-orbital solve.
    // Input symmetries and workspace are checked by the CI driver.
    class Direct {
    public:
        Direct(const CIIntegrals&, const Space&);
        VectorXd apply(const VectorXd&) const;
        VectorXd diagonal() const;

        // Includes the diagonal and output vector, excludes borrowed data.
        static std::size_t workspace(int k, int nAlpha, int nBeta);
    private:
        VectorXd twoElectrons(const VectorXd&) const;
        const CIIntegrals& in;
        const Space& space;
        int electrons;
        VectorXd one;
        MatrixXd halfERI;
        Eigen::MatrixXi pair;
    };
}
