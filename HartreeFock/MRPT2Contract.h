#pragma once
#include "MRPT2Space.h"
#include "MRPT2Solver.h"

namespace HartreeFock::PT {
    struct Block {
        std::vector<Occ> rows;
        MatrixXd U; // orthonormal columns in concatenated sector order
        VectorXd b;
        Index first = 0, offset = 0;
        int type = 0;
    };
    MatrixXd orthogonalize(MatrixXd& B,const MRPT2Options&,double& cutoff);
    double contractionBytes(const ActiveSpace&,const MRPT2Options&,PTBackend);
    Block contract(const Problem&,const Pattern&,const std::vector<Sector>&);
    void partiallyContracted(const Problem&);
    void caspt2(const Problem&);
}
