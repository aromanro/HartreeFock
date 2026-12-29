#include "CISelective.h"
#include "CIDetail.h"
#include "HartreeFockAlgorithm.h"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace HartreeFock::CI {
    namespace {
        // The largest intermediate has one index for each unordered AO
        // pair and one for each unordered active pair. The twelve M² terms
        // cover densities, potentials, AO slices, orbitals and GEMM buffers.
        std::size_t workspace(int orbitals, int active, bool gradient)
        {
            if (orbitals <= 0 || active <= 0 || active > orbitals)
                throw std::invalid_argument("Invalid selective CI orbital counts");
            const double m = orbitals, k = active;
            const double half = (m * (m + 1.) / 2.) * (k * (k + 1.) / 2.);
            const double elements = half + 12 * m * m + (gradient ? 0. : k*k*k*k);
            return checkedBytes(elements * sizeof(double), (std::numeric_limits<std::size_t>::max)());
        }

        // Add an AO slice B(i,j) = (pq|ij) to J[D] - K[D]/2, accounting
        // for its transposed pair (q,p) when p differs from q.
        void addPotential(MatrixXd& V, const MatrixXd& D, const MatrixXd& B, int p, int q)
        {
            const double J = (B.array() * D.array()).sum();
            V(p,q) += J;
            V.col(p).noalias() -= .5 * B * D.col(q);
            if (p != q) {
                V(q,p) += J;
                V.col(q).noalias() -= .5 * B * D.col(p);
            }
        }

        struct HalfTransform {
            MatrixXd active, fc, fa, half;
            double core;

            // Contract (pq|ij) over i,j into (pq|uv). Use the same AO slices
            // for the inactive potential and (for derivatives) the active one.
            HalfTransform(const HartreeFockAlgorithm& hf, const MatrixXd& C,
                const ActiveSpace& s, const CIDensity* density, std::size_t budget)
            {
                check(&hf.terminate);
                const auto* mol = hf.integralsRepository.getMolecule();
                const int m = hf.numberOfOrbitals;
                if (!mol || m <= 0 || C.rows() != m || C.cols() != m || !C.allFinite() ||
                    hf.h.rows() != m || hf.h.cols() != m || !hf.h.allFinite() ||
                    s.active.size() > static_cast<std::size_t>(m))
                    throw std::invalid_argument("Invalid selective CI input");
                const int k = static_cast<int>(s.active.size());
                if (workspace(m, k, density != nullptr) > budget)
                    throw std::length_error("Selective CI transform exceeds the workspace budget");
                ValidateActiveSpace(s, m, mol->alphaElectrons, mol->betaElectrons);
                const auto ao = hf.integralsRepository.GetSpatialIntegrals();
                active.resize(m,k);
                for (int u = 0; u < k; ++u) active.col(u) = C.col(s.active[u]);
                MatrixXd Dc = MatrixXd::Zero(m, m), Da;
                for (int i : s.inactive) Dc.noalias() += 2. * C.col(i) * C.col(i).transpose();
                fc.setZero(m,m);
                if (density) {
                    const Index kk = Index(k) * k;
                    if (density->one.rows() != k || density->one.cols() != k ||
                        density->pair.rows() != kk || density->pair.cols() != kk ||
                        !density->one.allFinite() || !density->pair.allFinite())
                        throw std::invalid_argument("Invalid selective CI orbital density");
                    Da.noalias() = active * density->one * active.transpose();
                    fa.setZero(m,m);
                }

                MatrixXd input(m,m), work(m,k), block(k,k);
                half.resize(Index(k)*(k+1)/2, Index(m)*(m+1)/2);
                Index pq = 0;
                for (int p = 0; p < m; ++p) {
                    check(&hf.terminate);
                    for (int q = 0; q <= p; ++q, ++pq) {
                        for (int i = 0; i < m; ++i)
                            for (int j = 0; j <= i; ++j)
                                input(i,j) = input(j,i) = ao(p,q,i,j);
                        if (!s.inactive.empty()) addPotential(fc, Dc, input, p, q);
                        if (density) addPotential(fa, Da, input, p, q);
                        work.noalias() = input * active;
                        block.noalias() = active.transpose() * work;
                        Index uv = 0;
                        for (int u = 0; u < k; ++u)
                            for (int v = 0; v <= u; ++v)
                                half(uv++,pq) = .5 * (block(u,v) + block(v,u));
                    }
                }
                core = mol->NuclearRepulsionEnergy() +
                    (Dc.array() * (hf.h.array() + .5 * fc.array())).sum();
                fc += hf.h;
            }

            // The fourth coefficient matrix is different for CASCI and
            // CASSCF. Share the first three indices, leaving (AO v | wx).
            template<class Visit> void contract(const HartreeFockAlgorithm& hf, Visit visit) const
            {
                const Index m = active.rows(), k = active.cols();
                MatrixXd input(m,m), work(m,k);
                Index wx = 0;
                for (Index w = 0; w < k; ++w) {
                    check(&hf.terminate);
                    for (Index x = 0; x <= w; ++x, ++wx) {
                        Index pq = 0;
                        for (Index p = 0; p < m; ++p)
                            for (Index q = 0; q <= p; ++q)
                                input(p,q) = input(q,p) = half(wx,pq++);
                        work.noalias() = input * active;
                        visit(w,x,work);
                    }
                }
            }
        };
    }

    std::size_t selectiveWorkspace(int orbitals, int active)
    {
        return workspace(orbitals, active, false);
    }

    std::size_t selectiveFockWorkspace(int orbitals, int active)
    {
        return workspace(orbitals, active, true);
    }

    CIIntegrals selective(const HartreeFockAlgorithm& hf, const MatrixXd& C,
        const ActiveSpace& space, std::size_t workspaceBytes)
    {
        const HalfTransform data(hf, C, space, nullptr, workspaceBytes);
        const auto& A = data.active;
        const Index k = A.cols();
        CIIntegrals result;
        result.core = data.core;
        MatrixXd block = A.transpose() * data.fc * A;
        if (!block.isApprox(block.transpose(), 1.e-9))
            throw std::runtime_error("Asymmetric selective CI one-electron integrals");
        result.h = .5 * (block + block.transpose());

        // Average the two orders of whole pairs before expanding to the
        // ordered pair layout used by CI. Iterate lower triangle pairs first.
        result.eri.resize(k*k, k*k);
        data.contract(hf, [&](Index w, Index x, const MatrixXd& work) {
            block.noalias() = A.transpose() * work;
            const Index a = w*k + x, b = x*k + w;
            for (Index u = 0; u < k; ++u)
                for (Index v = 0; v <= u; ++v) {
                    const Index c = u*k + v, d = v*k + u;
                    double value = .5 * (block(u,v) + block(v,u));
                    if (c < a) {
                        value = .5 * (result.eri(c,a) + value);
                        result.eri(c,a) = result.eri(c,b) = value;
                        result.eri(d,a) = result.eri(d,b) = value;
                    }
                    result.eri(a,c) = result.eri(a,d) = value;
                    result.eri(b,c) = result.eri(b,d) = value;
                }
        });
        if (!std::isfinite(result.core) || !result.h.allFinite() || !result.eri.allFinite())
            throw std::runtime_error("Non-finite selective CI integral");
        return result;
    }

    MatrixXd selectiveFock(const HartreeFockAlgorithm& hf, const MatrixXd& C,
        const ActiveSpace& space, const CIDensity& density, std::size_t workspaceBytes,
        VectorXd* fockDiagonal)
    {
        const HalfTransform data(hf, C, space, &density, workspaceBytes);
        const Index k = data.active.cols();
        if (fockDiagonal)
            *fockDiagonal = (C.transpose() * (data.fc + data.fa) * C).diagonal();
        // Keep the first index in AOs until all G columns have been formed.
        MatrixXd G = MatrixXd::Zero(C.rows(), C.cols());
        for (int i : space.inactive)
            G.col(i).noalias() = 2. * ((data.fc + data.fa) * C.col(i));
        MatrixXd columns = data.fc * data.active * density.one.transpose();
        data.contract(hf, [&](Index w, Index x, const MatrixXd& work) {
            // Sum both orders of the last density pair. Unlike an ERI,
            // a general 2-RDM has no symmetry within either pair.
            for (Index u = 0; u < k; ++u) {
                columns.col(u).noalias() += work * density.pair.block(u*k,w*k+x,k,1);
                if (w != x)
                    columns.col(u).noalias() += work * density.pair.block(u*k,x*k+w,k,1);
            }
        });
        for (Index u = 0; u < k; ++u) G.col(space.active[u]) = columns.col(u);
        MatrixXd result = C.transpose() * G;
        if (!result.allFinite()) throw std::runtime_error("Non-finite selective CI generalized Fock matrix");
        return result;
    }
}
