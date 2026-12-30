#include "CITracking.h"
#include "CIDetail.h"
#include "GaussianOverlap.h"
#include "Molecule.h"

#include <Eigen/LU>
#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace HartreeFock {
    namespace {
        using Eigen::Index;
        using Eigen::MatrixXd;
        using Eigen::VectorXd;

        std::vector<const Orbitals::ContractedGaussianOrbital*> basisOf(const Systems::Molecule& mol)
        {
            std::vector<const Orbitals::ContractedGaussianOrbital*> basis;
            for (const auto& atom : mol.atoms)
                for (const auto& shell : atom.shells)
                    for (const auto& orbital : shell.basisFunctions)
                        basis.push_back(&orbital);
            if (basis.empty()) throw std::invalid_argument("Empty AO basis in CI scan");
            return basis;
        }

        MatrixXd crossMO(const MatrixXd& left, const MatrixXd& right, const MatrixXd& ao)
        {
            if (!left.cols() || !right.cols() || left.rows() != ao.rows() ||
                right.rows() != ao.cols() || !left.allFinite() || !right.allFinite() || !ao.allFinite())
                throw std::invalid_argument("Invalid cross-geometry AO overlap or MO coefficients");
            return left.transpose() * ao * right;
        }

        double subspaceOverlap(const MatrixXd& mo, const std::vector<int>& rows, const std::vector<int>& cols)
        {
            if (rows.size() != cols.size()) return 0.;
            if (rows.empty()) return 1.;
            MatrixXd block(rows.size(),cols.size());
            for (size_t j = 0; j < cols.size(); ++j)
                for (size_t i = 0; i < rows.size(); ++i)
                    block(i,j) = mo(rows[i],cols[j]);
            const Eigen::JacobiSVD<MatrixXd> svd(block);
            if (svd.info() != Eigen::Success) throw std::runtime_error("CI subspace overlap SVD failed");
            return svd.singularValues().minCoeff();
        }

        std::vector<std::vector<int>> occupations(const ActiveSpace& s, int n)
        {
            auto lists = CIStrings(static_cast<int>(s.active.size()),n);
            for (auto& occ : lists) {
                for (int& v : occ) v = s.active[v];
                // Keep the same core-first convention on both sides. Sorting by
                // the original MO labels would change individual determinant signs.
                occ.insert(occ.begin(),s.inactive.begin(),s.inactive.end());
            }
            return lists;
        }

        MatrixXd minors(const MatrixXd& mo, const ActiveSpace& a, const ActiveSpace& b,
            int na, int nb, CI::Stop cancel)
        {
            const auto left = occupations(a,na);
            const auto right = occupations(b,nb);
            const auto n = left.front().size();
            MatrixXd minor(n,n), u(left.size(),right.size());
            for (size_t j = 0; j < right.size(); ++j) {
                CI::check(cancel);
                for (size_t i = 0; i < left.size(); ++i) {
                    for (size_t q = 0; q < n; ++q)
                        for (size_t p = 0; p < n; ++p)
                            minor(p,q) = mo(left[i][p],right[j][q]);
                    u(i,j) = n ? minor.determinant() : 1.;
                }
            }
            return u;
        }

        // Rectangular shortest-augmenting-path assignment. Maximizing the
        // total squared overlap avoids choosing the same state twice near a crossing.
        std::vector<int> assignment(const MatrixXd& overlap, const VectorXd& leftSpin,
            const VectorXd& rightSpin, CI::Stop cancel)
        {
            const int n = static_cast<int>(overlap.rows()), m = static_cast<int>(overlap.cols());
            VectorXd rows = VectorXd::Zero(n+1), cols = VectorXd::Zero(m+1);
            std::vector<int> matched(m+1), predecessor(m+1);
            for (int i = 1; i <= n; ++i) {
                CI::check(cancel);
                matched[0] = i;
                int col = 0;
                std::vector<bool> used(m+1);
                VectorXd cost = VectorXd::Constant(m+1,std::numeric_limits<double>::infinity());
                do {
                    used[col] = true;
                    const int row = matched[col];
                    int next = 0;
                    for (int j = 1; j <= m; ++j) if (!used[j]) {
                        if (std::abs(leftSpin[row-1]-rightSpin[j-1]) < 1.e-5) {
                            const double v = overlap(row-1,j-1);
                            const double c = -v*v - rows[row] - cols[j];
                            if (c < cost[j]) {
                                cost[j] = c;
                                predecessor[j] = col;
                            }
                        }
                        if (cost[j] < cost[next]) next = j;
                    }
                    if (!next) throw std::runtime_error("Insufficient matching spin roots for CI tracking");
                    const double delta = cost[next];
                    for (int j = 0; j <= m; ++j) {
                        if (used[j]) {
                            rows[matched[j]] += delta;
                            cols[j] -= delta;
                        } else cost[j] -= delta;
                    }
                    col = next;
                } while (matched[col] != 0);

                do {
                    const int prev = predecessor[col];
                    matched[col] = matched[prev];
                    col = prev;
                } while (col);
            }
            std::vector<int> output(n);
            for (int j=1; j<=m; ++j)
                if (matched[j]) output[matched[j]-1] = j-1;
            return output;
        }
    }

    MatrixXd CICrossOverlap(const Systems::Molecule& left, const Systems::Molecule& right,
        const std::atomic_bool* cancel)
    {
        const auto a = basisOf(left), b = basisOf(right);
        MatrixXd overlap(a.size(),b.size());
        for (size_t j=0; j<b.size(); ++j) {
            CI::check(cancel);
            for (size_t i=0; i<a.size(); ++i) {
                double sum = 0.;
                // Single-geometry shell IDs can coincide across the two molecules.
                // Integrate each pair directly so different centers never alias.
                for (const auto& u : a[i]->gaussianOrbitals)
                    for (const auto& v : b[j]->gaussianOrbitals) {
                        const GaussianIntegrals::GaussianOverlap ov(u.alpha,v.alpha,u.center,v.center,
                            u.angularMomentum,v.angularMomentum);
                        sum += u.normalizationFactor*v.normalizationFactor*u.coefficient*v.coefficient*
                            ov(u.angularMomentum,v.angularMomentum);
                    }
                overlap(i,j) = sum;
            }
        }
        // The two geometries may use different contractions or angular bases.
        if (left.spherical) overlap = (left.CartesianTransform().transpose()*overlap).eval();
        if (right.spherical) overlap = (overlap*right.CartesianTransform()).eval();
        if (!overlap.allFinite()) throw std::runtime_error("Non-finite cross-geometry overlap");
        return overlap;
    }

    MatrixXd TransportCIOrbitals(const MatrixXd& left, const MatrixXd& right, const MatrixXd& crossAO)
    {
        if (left.cols() != right.cols())
            throw std::invalid_argument("CI orbital transport requires equal frame sizes");
        const auto mo = crossMO(left,right,crossAO);
        const Eigen::JacobiSVD<MatrixXd, Eigen::ComputeFullU | Eigen::ComputeFullV> svd(mo);
        if (svd.info() != Eigen::Success || svd.singularValues().minCoeff() < 1.e-8)
            throw std::runtime_error("Lost orbital subspace in CI scan. Reduce the geometry step.");
        return right * svd.matrixV() * svd.matrixU().transpose();
    }

    CIStateMatch MatchCIStates(const CIResult& previous, const CIResult& current, const MatrixXd& crossAO,
        const std::atomic_bool* cancel, std::size_t workspaceBytes)
    {
        CI::check(cancel);
        auto validate = [](const CIResult& states) {
            const auto& s = states.space;
            const int k = static_cast<int>(s.active.size()), nc = static_cast<int>(s.inactive.size());
            ValidateActiveSpace(s,static_cast<int>(states.orbitalsAO.cols()),nc+s.nAlpha,nc+s.nBeta);
            if (states.coefficients.rows() != static_cast<Index>(CIDimension(k,s.nAlpha,s.nBeta)) ||
                !states.coefficients.allFinite() || !states.coefficients.cols() ||
                states.coefficients.cols() >= (std::numeric_limits<int>::max)() ||
                states.spinSquared.size() != states.coefficients.cols() || !states.spinSquared.allFinite())
                throw std::invalid_argument("Invalid CI states for overlap tracking");
        };
        validate(previous);
        validate(current);
        const auto& a = previous.space;
        const auto& b = current.space;
        const Index n = previous.coefficients.cols(), m = current.coefficients.cols();
        if (n > m || a.inactive.size()+a.nAlpha != b.inactive.size()+b.nAlpha ||
            a.inactive.size()+a.nBeta != b.inactive.size()+b.nBeta)
            throw std::invalid_argument("CI tracking requires matching populations and sufficient candidate states");

        const int ka = static_cast<int>(a.active.size()), kb = static_cast<int>(b.active.size());
        const double aa = static_cast<double>(CI::choose(ka,a.nAlpha)), ab = static_cast<double>(CI::choose(ka,a.nBeta));
        const double ba = static_cast<double>(CI::choose(kb,b.nAlpha)), bb = static_cast<double>(CI::choose(kb,b.nBeta));
        const double size = static_cast<double>((std::max)(previous.orbitalsAO.cols(),current.orbitalsAO.cols()));
        const double scratch = aa*ba + ab*bb + aa*ab + (std::min)(aa*bb,ba*ab) +
            (aa+ab+ba+bb)*(size+10.) + 12.*size*size + double(n)*m + 10.*m;
        CIStateMatch match;
        match.workspaceEstimate = CI::checkedBytes(sizeof(double)*scratch,
            workspaceBytes ? workspaceBytes : CIWorkspaceLimit({}));
        const auto mo = crossMO(previous.orbitalsAO,current.orbitalsAO,crossAO);
        match.activeOverlap = subspaceOverlap(mo,a.active,b.active);
        match.inactiveOverlap = subspaceOverlap(mo,a.inactive,b.inactive);
        const auto alpha = minors(mo,a,b,a.nAlpha,b.nAlpha,cancel);
        const auto beta = minors(mo,a,b,a.nBeta,b.nBeta,cancel);
        match.overlaps.resize(n,m);
        MatrixXd projected(alpha.rows(),beta.rows());
        for (Index j = 0; j < m; ++j) {
            CI::check(cancel);
            Eigen::Map<const MatrixXd> x(current.coefficients.col(j).data(),alpha.cols(),beta.cols());
            if (aa*bb <= ba*ab) projected.noalias() = (alpha*x) * beta.transpose();
            else projected.noalias() = alpha * (x*beta.transpose());
            match.overlaps.col(j).noalias() = previous.coefficients.transpose() *
                Eigen::Map<const VectorXd>(projected.data(),projected.size());
        }
        if (!match.overlaps.allFinite() || match.overlaps.cwiseAbs().maxCoeff() > 1.+1.e-6)
            throw std::runtime_error("CI state overlap failed normalization");
        match.current = assignment(match.overlaps,previous.spinSquared,current.spinSquared,cancel);
        match.ambiguous.resize(n);
        for (Index i=0; i<n; ++i) {
            const double assigned = std::abs(match.overlaps(i,match.current[i]));
            match.ambiguous[i] = assigned < .5;
            for (Index j=0; j<m; ++j)
                if (j != match.current[i] && std::abs(match.overlaps(i,j)) >= assigned-1.e-3)
                    match.ambiguous[i] = true;
        }
        return match;
    }

    double CIEnsembleOverlap(const MatrixXd& overlaps, const VectorXd& weights)
    {
        const Index n = weights.size();
        if (!n || overlaps.rows()<n || overlaps.cols()<n || !overlaps.allFinite() ||
            !weights.allFinite() || weights.minCoeff()<0. || weights.maxCoeff()<=0.)
            throw std::invalid_argument("Invalid CASSCF state overlap block");
        double bound = 1.;
        std::vector<bool> used(n);
        for (Index i=0; i<n; ++i) if (!used[i] && weights[i]>0.) {
            std::vector<int> block;
            for (Index j=i; j<n; ++j) if (weights[i]==weights[j]) {
                block.push_back(static_cast<int>(j));
                used[j] = true;
            }
            bound = (std::min)(bound,subspaceOverlap(overlaps,block,block));
        }
        return bound;
    }

    void AlignCIPhases(CIResult& current, const CIStateMatch& match)
    {
        const Index n = current.coefficients.cols();
        if (n != match.overlaps.cols() || match.current.size() != static_cast<size_t>(match.overlaps.rows()))
            throw std::invalid_argument("Mismatched CI phase assignment");
        std::vector<int> phase(n);
        for (Index i=0; i<match.overlaps.rows(); ++i) {
            const int j = match.current[i];
            if (j < 0 || j >= n || phase[j])
                throw std::invalid_argument("Invalid CI phase assignment");
            phase[j] = match.overlaps(i,j)<0. ? -1 : 1;
        }
        for (const auto& line : current.spectrum.transitions)
            if (line.lowerState >= n || line.upperState >= n)
                throw std::invalid_argument("Invalid CI transition indices");
        for (Index j=0; j<n; ++j)
            if (phase[j]<0) current.coefficients.col(j) *= -1.;
        for (auto& line : current.spectrum.transitions) {
            if ((phase[line.lowerState]<0) != (phase[line.upperState]<0)) {
                line.transitionDipole *= -1.;
                if (line.reverseTransitionDipole) *line.reverseTransitionDipole *= -1.;
            }
        }
    }
}
