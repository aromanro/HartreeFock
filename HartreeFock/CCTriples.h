#pragma once

#include "CCSpace.h"
#include <array>

namespace HartreeFock::EOM::triples_detail {
    using Eigen::Index;
    using Eigen::VectorXd;

    inline Index pairs(Index n) { return n * (n - 1) / 2; }

    // Antisymmetric first pair (i < j), followed by an unrestricted index k.
    inline Index column(int i, int j, int k, int count) { return (pairs(j) + i) * count + k; }

    inline double get(const VectorXd& x, int n) {
        return n > 0 ? x[n - 1] : n < 0 ? -x[-n - 1] : 0.;
    }

    struct Split {
        int i, j, k, sign;
    };
    using Splits = std::array<Split, 3>;

    inline Splits split(int i, int j, int k) {
        return { { { i,j,k,1 }, { i,k,j,-1 }, { j,k,i,1 } } };
    }

    // Each determinant occurs once. The two sets of three signed splits
    // implement P(ij/k)P(ab/c) without a stored six-index T3 tensor.
    template<class Visit>
    void forTriples(const Space& s, Visit visit) {
        for (int i = 0; i < s.o; ++i)
            for (int j = i + 1; j < s.o; ++j)
                for (int k = j + 1; k < s.o; ++k) {
                    const auto holes = split(i, j, k);
                    const int spin = s.alpha(i) + s.alpha(j) + s.alpha(k);
                    const double occupied = s.eps(i) + s.eps(j) + s.eps(k);
                    for (int a = 0; a < s.v; ++a) {
                        s.check();
                        for (int b = a + 1; b < s.v; ++b)
                            for (int c = b + 1; c < s.v; ++c) {
                                const int A = s.o + a, B = s.o + b, C = s.o + c;
                                if (spin != s.alpha(A) + s.alpha(B) + s.alpha(C)) continue;
                                visit(holes, split(a, b, c), s.eps(A) + s.eps(B) + s.eps(C) - occupied);
                            }
                    }
                }
    }

    // M(G,X2) = P(ij/k)P(ab/c) [G_abke X_ij^ec - G_cmij X_mk^ab].
    // Pass a signed doubles index and the corresponding integral to the
    // caller so the same contraction can also be applied in reverse.
    template<class Visit>
    void doublesTerms(const Space& s, const Split& h, const Split& p, Visit visit) {
        const int sign = h.sign * p.sign;
        const Index abk = column(p.i, p.j, h.k, s.o), ijc = column(h.i, h.j, p.k, s.v);
        for (int e = 0; e < s.v; ++e) {
            const int n = s.twice(h.i, h.j, e, p.k);
            if (n) visit(sign * n, s.g(s.o + p.i, s.o + p.j, h.k, s.o + e), true, e, abk);
        }
        for (int m = 0; m < s.o; ++m) {
            const int n = s.twice(m, h.k, p.i, p.j);
            if (n) visit(-sign * n, s.g(s.o + p.k, m, h.i, h.j), false, m, ijc);
        }
    }

    // Connected [V,T2] and disconnected V*T1 contributions in the
    // canonical spin-orbital basis, with all permutation signs included.
    inline double connectedMoment(const Space& s, const VectorXd& t,
        const Splits& holes, const Splits& particles)
    {
        double moment = 0.;
        for (const auto& h : holes)
            for (const auto& p : particles)
                doublesTerms(s, h, p, [&](int n, double g, bool, int, Index) {
                    moment += g * get(t, n);
                });
        return moment;
    }

    inline double singlesTerm(const Space& s, const VectorXd& t, const Split& h, const Split& p)
    {
        return h.sign * p.sign * get(t, s.single(h.k, p.k))
            * s.g(h.i, h.j, s.o + p.i, s.o + p.j);
    }
}
