#pragma once

#include "CIDirect.h"
#include <cmath>
#include <limits>

inline void checkCIDirect()
{
    using namespace HartreeFock;
    using namespace HartreeFock::CI;
    // Independent Slater-Condon matrix on nonzero, nonsparse integrals.
    // Include empty and full strings, both two-electron shortcuts, and a
    // final partial tile in the general blocked contraction.
    for (int k : {1, 4, 6}) {
        CIIntegrals in;
        in.core = -.37;
        in.h.resize(k,k);
        in.eri.resize(k*k,k*k);
        for (int p = 0; p < k; ++p)
            for (int q = 0; q <= p; ++q) {
                in.h(p,q) = in.h(q,p) = std::sin(.4 + p*k + q);
                for (int r = 0; r < k; ++r)
                    for (int s = 0; s <= r; ++s) {
                        const double v = std::cos(.27 + (1+p*k+q)*(1+r*k+s));
                        for (int a : {p*k+q,q*k+p})
                            for (int b : {r*k+s,s*k+r}) in.eri(a,b) = v;
                    }
            }
        std::atomic_bool stop{false};
        for (int na = 0; na <= k; ++na) for (int nb = 0; nb <= k; ++nb) {
            if (k == 6 && (na != 3 || nb != 2)) continue;
            const Space space(allActive(k,na,nb),&stop);
            const Direct direct(in,space);
            const MatrixXd h = dense(in,space);
            if ((h.diagonal() - direct.diagonal()).norm() > 1.e-11)
                throw std::runtime_error("Incorrect CI determinant diagonal");
            if (k <= 4) {
                for (Index j = 0; j < space.dim; ++j)
                    if ((direct.apply(VectorXd::Unit(space.dim,j)) - h.col(j)).norm() > 1.e-11)
                        throw std::runtime_error("Direct CI basis action disagrees with dense CI");
            }
            const VectorXd x = VectorXd::LinSpaced(space.dim,-.5,.9);
            if ((direct.apply(x) - h*x).norm() > 1.e-10)
                throw std::runtime_error("Direct CI vector product disagrees with dense CI");
            stop = true;
            try {
                direct.apply(x);
                throw std::logic_error("Direct CI ignored cancellation");
            } catch (const std::runtime_error&) {}
            stop = false;
        }
    }
    try {
        Direct::workspace((std::numeric_limits<int>::max)(), 3, 0);
        throw std::logic_error("Direct CI accepted excessive workspace");
    } catch (const std::length_error&) {}
}
