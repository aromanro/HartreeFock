#include "MRPT2Integrals.h"
#include "HartreeFockAlgorithm.h"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <limits>

namespace HartreeFock::PT {
    using Eigen::Index;
    using Eigen::MatrixXd;

    namespace {
        MatrixXd reorder(const CIResult& ci, const std::vector<int>& frozen)
        {
            const auto& s = ci.space;
            const auto& C = ci.orbitalsAO;
            std::vector<bool> fixed(C.cols(), false);
            for (int i : frozen) {
                if (std::find(s.inactive.begin(), s.inactive.end(), i) == s.inactive.end() || fixed[i])
                    throw std::invalid_argument("PT-frozen indices must be distinct inactive orbitals");
                fixed[i] = true;
            }
            MatrixXd ordered(C.rows(), C.cols());
            int j = 0;
            for (bool lock : {true, false})
                for (int i : s.inactive)
                    if (fixed[i] == lock) ordered.col(j++) = C.col(i);
            for (int t : s.active) ordered.col(j++) = C.col(t);
            for (int a : s.external) ordered.col(j++) = C.col(a);
            return ordered;
        }

        // F is the spin-free *one-body* operator, including the potential
        // of both the frozen and correlated inactive pairs exactly once.
        MatrixXd stateFock(const HartreeFockAlgorithm& hf, const MatrixXd& C,
            int nc, const MatrixXd& gamma)
        {
            const int m = hf.numberOfOrbitals;
            const auto active = C.middleCols(nc, gamma.rows());
            MatrixXd D = active * gamma * active.transpose();
            if (nc) D.noalias() += 2. * C.leftCols(nc) * C.leftCols(nc).transpose();
            const auto ao = hf.integralsRepository.GetSpatialIntegrals();
            MatrixXd F = hf.h;
            for (int p = 0; p < m; ++p) {
                CI::check(&hf.terminate);
                for (int q = 0; q <= p; ++q) {
                    double potential = 0.;
                    for (int s = 0; s < m; ++s)
                        for (int r = 0; r < m; ++r)
                            potential += D(r,s) * (ao(p,q,r,s) - .5 * ao(p,r,q,s));
                    F(p,q) += potential;
                    if (p != q) F(q,p) += potential;
                }
            }
            MatrixXd f = C.transpose() * F * C;
            if (!f.allFinite() || !f.isApprox(f.transpose(), 1.e-9))
                throw std::runtime_error("Invalid PT2 generalized Fock matrix");
            return .5 * (f + f.transpose());
        }

        void rotateBlock(Integrals& data, int first, int count)
        {
            if (count < 2) return;
            auto& f = data.f;
            Eigen::SelfAdjointEigenSolver<MatrixXd> eig(f.block(first, first, count, count));
            if (eig.info() != Eigen::Success)
                throw std::runtime_error("PT2 semicanonicalization failed");
            const auto& U = eig.eigenvectors();
            auto C = data.C.middleCols(first, count);
            C = (C * U).eval();
            // Rotate full rows and columns. CASPT2 needs all cross-block couplings.
            auto columns = f.middleCols(first, count);
            columns = (columns * U).eval();
            auto rows = f.middleRows(first, count);
            rows = (U.transpose() * rows).eval();
        }

        std::size_t pairNumber(int p, int q, int m, int n)
        {
            if (p < q) std::swap(p,q);
            if (q >= n)
                throw std::logic_error("PT2 selective ERIs cannot address an external-external pair");
            // Pairs are (i,p) for i in [0,n) and p in [i,m).
            return std::size_t(q) * (2 * std::size_t(m) - q + 1) / 2 + (p - q);
        }

        std::size_t packed(std::size_t a, std::size_t b)
        {
            if (a < b) std::swap(a,b);
            return a * (a + 1) / 2 + b;
        }

        // Build only (ip|jq), with i,j in inactive+active and p,q arbitrary.
        // Holding one i fixed bounds the transient (ip|mu nu) table by O(M^3).
        // The Fock matrix has already been formed in AOs, so no (ab|ij) block
        // with two virtual indices on the same pair is needed.
        void transformMixed(const HartreeFockAlgorithm& hf, Integrals& a)
        {
            const auto ao = hf.integralsRepository.GetSpatialIntegrals();
            const auto& C = a.C;
            const int m = a.m, n = a.inactive + a.k;
            const auto pairs = pairNumber(m-1,n-1,m,n) + 1;
            a.mixed.resize(pairs * (pairs + 1) / 2);
            MatrixXd half(m, Index(m) * (m + 1) / 2);
            MatrixXd slice(m,m), work(m,n), block(m,n);
            Eigen::VectorXd column(m);
            std::size_t ip = 0;
            for (int i = 0; i < n; ++i) {
                Index muNu = 0;
                for (int mu = 0; mu < m; ++mu) {
                    CI::check(&hf.terminate);
                    for (int nu = 0; nu <= mu; ++nu, ++muNu) {
                        for (int x = 0; x < m; ++x)
                            for (int y = 0; y <= x; ++y)
                                slice(x,y) = slice(y,x) = ao(mu,nu,x,y);
                        column.noalias() = slice * C.col(i);
                        half.col(muNu).tail(m-i).noalias() = C.rightCols(m-i).transpose() * column;
                    }
                }
                for (int p = i; p < m; ++p, ++ip) {
                    CI::check(&hf.terminate);
                    muNu = 0;
                    for (int mu = 0; mu < m; ++mu)
                        for (int nu = 0; nu <= mu; ++nu)
                            slice(mu,nu) = slice(nu,mu) = half(p,muNu++);
                    work.noalias() = slice * C.leftCols(n);
                    block.noalias() = C.transpose() * work;
                    if (!block.allFinite()) throw std::runtime_error("Invalid mixed PT2 integral");
                    std::size_t jq = 0;
                    for (int j = 0; j < n; ++j)
                        for (int q = j; q < m; ++q, ++jq) {
                            double& value = a.mixed[packed(ip,jq)];
                            value = jq < ip ? .5 * (value + block(q,j)) : block(q,j);
                        }
                }
            }
        }

        CIIntegrals reduce(const Integrals& a, double nuclear, CI::Stop stop)
        {
            const int n = a.inactive, k = a.k;
            CIIntegrals b;
            b.core = nuclear;
            for (int i = 0; i < n; ++i) {
                b.core += 2. * a.h(i,i);
                for (int j = 0; j < n; ++j)
                    b.core += 2. * a.eri(i,i,j,j) - a.eri(i,j,j,i);
            }
            b.h = a.h.block(n,n,k,k);
            b.eri.resize(Index(k)*k, Index(k)*k);
            for (int p = 0; p < k; ++p) {
                CI::check(stop);
                for (int q = 0; q < k; ++q) {
                    for (int i = 0; i < n; ++i)
                        b.h(p,q) += 2. * a.eri(n+p,n+q,i,i) - a.eri(n+p,i,i,n+q);
                    for (int r = 0; r < k; ++r)
                        for (int s = 0; s < k; ++s)
                            b.eri(r*k+s,p*k+q) = a.eri(n+p,n+q,n+r,n+s);
                }
            }
            if (!std::isfinite(b.core) || !b.h.allFinite() || !b.eri.allFinite())
                throw std::runtime_error("Invalid PT2 active Hamiltonian");
            return b;
        }
    }

    std::size_t integralBytes(int m, int inactive, int k, bool selective)
    {
        if (m < 1 || k < 1 || inactive < 0 || inactive > m - k)
            throw std::invalid_argument("Invalid PT2 orbital counts");
        const double ao = m * (m + 1.) / 2.;
        const double n = inactive + k;
        const double pairs = selective ? n * (m - .5 * (n - 1.)) : ao;
        // Packed ERIs, half transform, expanded active tensor, matrices,
        // diagonalization work arrays and temporaries. Excludes HF-owned AOs.
        const double count = pairs * (pairs + 1.) / 2. + (selective ? m : pairs) * ao
            + std::pow(double(k), 4) + 16. * m * m;
        return CI::checkedBytes(count * sizeof(double), (std::numeric_limits<std::size_t>::max)());
    }

    double Integrals::eri(int p, int q, int r, int s) const
    {
        if (mixed.empty()) return full(p,q,r,s);
        const int n = inactive + k;
        return mixed[packed(pairNumber(p,q,m,n), pairNumber(r,s,m,n))];
    }

    Integrals integrals(const HartreeFockAlgorithm& hf, const CIResult& ci,
        const MatrixXd& gamma, const std::vector<int>& frozenInactive,
        bool selective, std::size_t limit)
    {
        CI::check(&hf.terminate);
        const auto* mol = hf.integralsRepository.getMolecule();
        if (!mol) throw std::invalid_argument("PT2 requires a molecular reference");
        const int m = hf.numberOfOrbitals;
        ValidateActiveSpace(ci.space, m, mol->alphaElectrons, mol->betaElectrons);
        const int k = static_cast<int>(ci.space.active.size());
        const int n = static_cast<int>(ci.space.inactive.size());
        if (integralBytes(m,n,k,selective) > limit)
            throw std::length_error("PT2 integral transform exceeds the workspace budget");
        if (ci.orbitalsAO.rows() != m || ci.orbitalsAO.cols() != m || !ci.orbitalsAO.allFinite() ||
            gamma.rows() != k || gamma.cols() != k || !gamma.allFinite() ||
            !gamma.isApprox(gamma.transpose(), 1.e-9))
            throw std::invalid_argument("Invalid PT2 orbitals or active density");

        Integrals a;
        a.m = m;
        a.inactive = n;
        a.k = k;
        a.frozen = static_cast<int>(frozenInactive.size());
        a.C = reorder(ci, frozenInactive);
        a.f = stateFock(hf, a.C, n, gamma);
        rotateBlock(a, a.frozen, n - a.frozen);
        rotateBlock(a, n + k, m - n - k);
        a.f = (.5 * (a.f + a.f.transpose())).eval();
        a.f0 = 2. * a.f.diagonal().head(n).sum() +
            (a.f.block(n,n,k,k).array() * gamma.array()).sum();
        a.h = a.C.transpose() * hf.h * a.C;
        a.h = (.5 * (a.h + a.h.transpose())).eval();
        if (!a.h.allFinite() || !std::isfinite(a.f0))
            throw std::runtime_error("Invalid PT2 semicanonical integrals");

        CI::check(&hf.terminate);
        if (selective) transformMixed(hf,a);
        else a.full = hf.integralsRepository.TransformSpatialIntegrals(a.C);
        a.active = reduce(a, mol->NuclearRepulsionEnergy(), &hf.terminate);
        return a;
    }
}
