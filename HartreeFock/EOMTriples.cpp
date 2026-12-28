#include "EOMTriples.h"
#include "CCTriples.h"

#include <cmath>
#include <stdexcept>

namespace HartreeFock::EOM {
    using namespace triples_detail;

    namespace {
        using Eigen::MatrixXd;

        // The two blocks of [V,R1] needed for M([V,R1],T2_corr).
        void rotate(const Space& s, const VectorXd& r, MatrixXd& abie, MatrixXd& amij) {
            const int o = s.o, v = s.v;
            MatrixXd r1(o, v);
            for (int i = 0; i < o; ++i)
                for (int a = 0; a < v; ++a)
                    r1(i, a) = get(r, s.single(i, a));

            for (int a = 0; a < v; ++a) {
                s.check();
                const int A = o + a;
                for (int b = a + 1; b < v; ++b) {
                    const int B = o + b;
                    for (int i = 0; i < o; ++i)
                        for (int e = 0; e < v; ++e) {
                            const int E = o + e;
                            double x = 0.;
                            for (int f = 0; f < v; ++f)
                                x += s.g(A, B, o + f, E) * r1(i, f);
                            for (int m = 0; m < o; ++m)
                                x -= s.g(m, B, i, E) * r1(m, a) + s.g(A, m, i, E) * r1(m, b);
                            abie(e, column(a, b, i, o)) = x;
                        }
                }
                for (int i = 0; i < o; ++i)
                    for (int j = i + 1; j < o; ++j)
                        for (int m = 0; m < o; ++m) {
                            double x = 0.;
                            for (int f = 0; f < v; ++f)
                                x += s.g(A, m, o + f, j) * r1(i, f) + s.g(A, m, i, o + f) * r1(j, f);
                            for (int n = 0; n < o; ++n)
                                x -= s.g(n, m, i, j) * r1(n, a);
                            amij(m, column(i, j, a, v)) = x;
                        }
            }
        }
    }

    Triples::Triples(const Space& s, const VectorXd& t) : corrected(t), space(s) {
        if (t.size() != s.size() || !t.allFinite()) throw std::invalid_argument("Invalid CCSD amplitudes");
        if (s.o < 3 || s.v < 3) return;
        const Index nv = pairs(s.v) * s.o, no = pairs(s.o) * s.v;
        // The rotated blocks in shift() coexist with both of these matrices.
        if (2. * sizeof(double) * (nv * s.v + no * s.o) > 512. * 1024 * 1024)
            throw std::length_error("EOM triples workspace exceeded. Reduce the basis size.");
        vvov = MatrixXd::Zero(s.v, nv);
        vooo = MatrixXd::Zero(s.o, no);
        VectorXd delta = VectorXd::Zero(s.size());
        forTriples(s, [&](const Splits& holes, const Splits& particles, double gap) {
            const double moment = connectedMoment(s, t, holes, particles);
            if (moment == 0.) return;
            if (std::abs(gap) < 1.e-10)
                throw std::runtime_error("Singular ground-state triples denominator");
            const double t3 = -moment / gap;

            // Project V*T3 into singles and doubles, and accumulate the
            // explicit T3 pieces of Hbar_abie and Hbar_amij (Eq. 17).
            for (const auto& h : holes)
                for (const auto& p : particles) {
                    const double x = h.sign * p.sign * t3;
                    const int k = s.single(h.k, p.k);
                    if (k) delta[std::abs(k) - 1] += (k > 0 ? x : -x) * s.g(h.i, h.j, s.o + p.i, s.o + p.j);
                    doublesTerms(s, h, p, [&](int n, double g, bool virtualRow, int row, Index col) {
                        delta[std::abs(n) - 1] += (n > 0 ? t3 : -t3) * g;
                        if (virtualRow)
                            vvov(row, col) -= x * s.g(h.i, h.j, s.o + row, s.o + p.k);
                        else
                            vooo(row, col) += x * s.g(row, h.k, s.o + p.i, s.o + p.j);
                    });
                }
        });
        for (int n = 0; n < s.size(); ++n) {
            if (delta[n] == 0.) continue;
            if (std::abs(s.gaps[n]) < 1.e-10)
                throw std::runtime_error("Singular CCSD(T)(a) amplitude denominator");
            corrected[n] -= delta[n] / s.gaps[n];
        }
        if (!corrected.allFinite()) throw std::runtime_error("Invalid CCSD(T)(a) amplitudes");
    }

    void Triples::addAction(VectorXd& result, const VectorXd& input, bool transpose) const {
        if (result.size() != space.size() || input.size() != space.size())
            throw std::invalid_argument("Incorrect triples action dimensions");
        if (!vvov.size()) return;
        const auto& s = space;
        for (int d = s.singles; d < s.size(); ++d) {
            const auto [i, a, j, b] = s.states[d];
            auto add = [&](int n, double w) {
                if (!n) return;
                if (n < 0) w = -w;
                if (transpose) result[std::abs(n) - 1] += w * input[d];
                else result[d] += w * input[std::abs(n) - 1];
            };
            for (int e = 0; e < s.v; ++e) {
                add(s.single(j, e), vvov(e, column(a, b, i, s.o)));
                add(s.single(i, e), -vvov(e, column(a, b, j, s.o)));
            }
            for (int m = 0; m < s.o; ++m) {
                add(s.single(m, b), -vooo(m, column(i, j, a, s.v)));
                add(s.single(m, a), vooo(m, column(i, j, b, s.v)));
            }
        }
    }

    double Triples::shift(double omega, const VectorXd& left, const VectorXd& right) const {
        if (left.size() != space.size() || right.size() != space.size() || !std::isfinite(omega))
            throw std::invalid_argument("Invalid EOM state in triples correction");
        if (!vvov.size()) return 0.;
        const auto& s = space;
        const double overlap = left.dot(right);
        if (std::abs(overlap) < 1.e-12)
            throw std::runtime_error("Vanishing left/right EOM overlap in triples correction");
        MatrixXd abie(vvov.rows(), vvov.cols()), amij(vooo.rows(), vooo.cols());
        rotate(s, right, abie, amij);

        // Eq. 33. The disconnected V*L1 term belongs only to the left
        // numerator. The connected term [[V,R1],T2_corr] enters on the right.
        double energy = 0.;
        forTriples(s, [&](const Splits& holes, const Splits& particles, double gap) {
            double l3 = 0., r3 = 0.;
            for (const auto& h : holes)
                for (const auto& p : particles) {
                    l3 += singlesTerm(s, left, h, p);
                    doublesTerms(s, h, p, [&](int n, double g, bool virtualRow, int row, Index col) {
                        l3 += g * get(left, n);
                        r3 += g * get(right, n) + (virtualRow ? abie(row, col) : amij(row, col)) * get(corrected, n);
                    });
                }
            if (l3 == 0. || r3 == 0.) return;
            if (std::abs(omega - gap) < 1.e-10)
                throw std::runtime_error("Excited state at a triples pole. Use EOM-CCSD without the star correction.");
            energy += l3 * r3 / (omega - gap);
        });
        energy /= overlap;
        if (!std::isfinite(energy)) throw std::runtime_error("Invalid EOM triples correction");
        return energy;
    }
}
