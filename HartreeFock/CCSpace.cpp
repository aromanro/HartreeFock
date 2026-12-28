#include "CCSpace.h"
#include "SpinOrbitalSpace.h"
#include "MOIntegrals.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace HartreeFock::EOM {

    Space::Space(RestrictedHartreeFock& hf) : restricted(true), stop(hf.terminate)
    {
        MOIntegrals integrals(hf);
        const auto& r = hf.GetMomentMatrix();
        const Eigen::MatrixXd* axes[] = { &r.matrix, &r.matrixY, &r.matrixZ };
        initialize(SpinOrbitalSpace(hf), integrals, hf.C, hf.C, axes);
    }

    Space::Space(UnrestrictedHartreeFock& hf) : stop(hf.terminate)
    {
        MOIntegrals integrals(hf);
        const auto& r = hf.GetMomentMatrix();
        const Eigen::MatrixXd* axes[] = { &r.matrix, &r.matrixY, &r.matrixZ };
        initialize(SpinOrbitalSpace(hf), integrals, hf.Cplus, hf.Cminus, axes);
    }

    void Space::check() const
    {
        if (stop) throw std::runtime_error("Coupled cluster calculation cancelled");
    }

    void Space::initialize(const SpinOrbitalSpace& orbitals, MOIntegrals& integrals,
        const Eigen::MatrixXd& up, const Eigen::MatrixXd& down, const Eigen::MatrixXd* const axes[])
    {
        check();
        o = orbitals.numberOfOccupied();
        v = orbitals.numberOfVirtual();
        const int n = o + v;
        if (!o || !v) return;

        // Budget the pair cache and transformation, ordered intermediates, tangent
        // buffers, DIIS history and contraction workspaces before any large allocation.
        const double ov = double(o) * v;
        const double bytes = std::pow(double(n), 4) + 8. * (60 * ov * ov +
            5 * ov * (double(o) * o + double(v) * v) + 6 * std::pow(double(o), 4));
        if (bytes > (sizeof(void*) == 8 ? 2.0 : 0.4) * 1024 * 1024 * 1024)
            throw std::length_error("CCSD workspace too large. Choose a smaller basis set.");

        std::vector<SpinOrbital> mo;
        for (int p = 0; p < n; ++p) {
            mo.push_back(p < o ? orbitals.occupied(p) : orbitals.virtualOrbital(p - o));
            energies.push_back(p < o ? orbitals.occupiedEnergy(p) : orbitals.virtualEnergy(p - o));
            spins.push_back(mo.back().spin == Spin::Alpha);
        }

        singlesMap.resize(o * v);
        doublesMap.resize(o * o * v * v);
        for (int i = 0; i < o; ++i)
            for (int a = 0; a < v; ++a)
                if (alpha(i) == alpha(o + a)) {
                    states.push_back({ i, a });
                    singlesMap[i * v + a] = size();
                }
        singles = size();
        for (int i = 0; i < o; ++i)
            for (int j = i + 1; j < o; ++j)
                for (int a = 0; a < v; ++a)
                    for (int b = a + 1; b < v; ++b)
                        if (alpha(i) + alpha(j) == alpha(o + a) + alpha(o + b)) {
                            states.push_back({ i, a, j, b });
                            const int ij = (i * o + j) * v * v, ji = (j * o + i) * v * v;
                            doublesMap[ij + a * v + b] = doublesMap[ji + b * v + a] = size();
                            doublesMap[ji + a * v + b] = doublesMap[ij + b * v + a] = -size();
                        }

        gaps.resize(size());
        for (int k = 0; k < size(); ++k) {
            const auto [i, a, j, b] = states[k];
            gaps[k] = eps(o + a) - eps(i);
            if (j >= 0) gaps[k] += eps(o + b) - eps(j);
            if (!std::isfinite(gaps[k]) || gaps[k] < 1.e-8)
                throw std::domain_error("CCSD requires a positive, nonzero orbital gap");
        }

        for (int d = 0; d < 3; ++d) {
            const auto& ao = *axes[d];
            if (ao.rows() != up.rows() || ao.cols() != up.rows() || !ao.allFinite())
                throw std::logic_error("Invalid CCSD AO dipole matrix");
            const Eigen::MatrixXd a = -up.transpose() * ao * up;
            const Eigen::MatrixXd b = restricted ? a : (-down.transpose() * ao * down).eval();
            dipole[d].setZero(n, n);
            for (int p = 0; p < n; ++p)
                for (int q = 0; q < n; ++q)
                    if (alpha(p) == alpha(q))
                        dipole[d](p, q) = (alpha(p) ? a : b)(mo[p].mo, mo[q].mo);
        }

        // Cache <pq||rs> once per unordered pair of antisymmetric pairs, in
        // three spin sectors. The MO transformation can be freed afterwards.
        pairs.resize(n * n);
        std::array<std::vector<std::pair<int, int>>, 3> sectors;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) {
                auto& block = sectors[alpha(p) + alpha(q)];
                block.emplace_back(p, q);
                pairs[p * n + q] = static_cast<int>(block.size());
                pairs[q * n + p] = -pairs[p * n + q];
            }
        for (int spin = 0; spin < 3; ++spin) {
            const auto& block = sectors[spin];
            eri[spin].reserve(block.size() * (block.size() + 1) / 2);
            for (size_t x = 0; x < block.size(); ++x) {
                check();
                const auto [p, q] = block[x];
                for (size_t y = 0; y <= x; ++y) {
                    const auto [r, s] = block[y];
                    eri[spin].push_back(integrals.antisymmetrized(mo[p], mo[q], mo[r], mo[s]));
                }
            }
        }
    }
}
