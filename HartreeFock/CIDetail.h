#pragma once
#include "CI.h"
#include <stdexcept>

namespace HartreeFock::CI {
    using Eigen::Index;
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    using Stop = const std::atomic_bool*;

    inline void check(Stop stop) {
        if (stop && *stop) throw std::runtime_error("CI calculation cancelled");
    }

    // Mutate a sorted occupied list, returning the phase of a single ladder operator.
    int act(std::vector<int>& occupied, int slot, bool create);
    std::size_t choose(int k, int n);
    std::size_t checkedBytes(double bytes, std::size_t limit);
    std::size_t densityWorkspace(const ActiveSpace&, bool two);
    std::size_t transformWorkspace(int m,int k);
    ActiveSpace allActive(int m, int na, int nb);
    struct Link {
        int p, q, sign;
        Index target;
    };
    struct Strings {
        std::vector<std::vector<int>> occ;
        std::vector<std::vector<Link>> links;
        Strings(int k, int n, Stop stop);
    };
    struct Space {
        int k;
        Strings alpha, beta;
        Index rows, cols, dim;
        Stop stop;
        Space(const ActiveSpace& s, Stop cancel);
        std::vector<int> determinant(Index d) const;
        template<class Visit> void eachLink(Index d, Visit visit) const {
            const Index a=d%rows, b=d/rows;
            for (const auto& l : alpha.links[a]) visit(l.p,l.q,l.target+rows*b,l.sign);
            for (const auto& l : beta.links[b]) visit(l.p,l.q,a+rows*l.target,l.sign);
        }
    };
    MatrixXd dense(const CIIntegrals&, const Space&);
    MatrixXd spinAction(const Space&, const Eigen::Ref<const MatrixXd>&);
    CIDensity densities(const Space&, const Eigen::Ref<const VectorXd>& bra,
        const Eigen::Ref<const VectorXd>& ket, bool two);
    void properties(const HartreeFockAlgorithm&, CIResult&);
    std::vector<Spectral::ElectronicTransition> transitions(const HartreeFockAlgorithm&,
        const CIResult&, const VectorXd& energies, int lower);
    MatrixXd startingOrbitals(const HartreeFockAlgorithm&, const MatrixXd& supplied);
    std::size_t aoSignature(const HartreeFockAlgorithm&);
    CIIntegrals transform(const HartreeFockAlgorithm&, const MatrixXd& C,
        const ActiveSpace&, std::size_t workspaceBytes);
}
