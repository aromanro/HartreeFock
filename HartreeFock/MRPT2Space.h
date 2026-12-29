#pragma once
#include "MRPT2Detail.h"
#include <functional>

namespace HartreeFock::PT {
    using Occ = std::vector<int>;
    struct Pattern {
        Occ holes, particles; // unordered spatial multisets
        int type() const;
        double offset(const Integrals&) const;
    };
    void patterns(const Integrals&, const std::function<void(const Pattern&)>&);
    struct Sector {
        Occ holes, particles; // spin slots, alpha first then beta
        int na, nb;
        Index start, size;
    };
    std::vector<Sector> sectors(const Pattern&, const Integrals&, const ActiveSpace&);
    Occ embed(const Integrals&, const Occ& active, const Sector& outside = {});
    Index rank(const Occ&, int m, Index alphaCount);

    // Independent small-system oracle indexed by full determinant rank.
    struct Reference {
        VectorXd source;
        double variance = 0.;
        Index alphaCount = 0;
    };
    Reference reference(const Integrals&, const CI::Space&, const VectorXd& root,
        double energy, double nuclear, bool compareDense = false);
    VectorXd gather(const Reference&, const Integrals&, const Sector&, const CI::Space&);

    struct Problem {
        const Integrals& a;
        const CI::Space& parent;
        const ActiveSpace& s;
        const VectorXd& root;
        const Reference& ref;
        const MRPT2Options& options;
        MRPT2State& out;
        VectorXd source(const Sector&, const CI::Space&) const;
    };
    void stronglyContracted(const Problem&);
}
