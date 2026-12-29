#include "CASSCF.h"
#include "CIDetail.h"
#include "CISelective.h"
#include "CITracking.h"
#include "HartreeFockAlgorithm.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace HartreeFock {
    namespace {
        using Eigen::Index;
        using Eigen::MatrixXd;
        using Eigen::VectorXd;

        void checkCancel(const std::atomic_bool* cancel)
        {
            if (cancel && *cancel) throw std::runtime_error("CASSCF cancelled");
        }

        VectorXd normalizedWeights(const std::vector<double>& weights, Index roots)
        {
            if (weights.empty() || weights.size() > static_cast<size_t>(roots))
                throw std::invalid_argument("CASSCF requires one available root for each weight");
            VectorXd w = Eigen::Map<const VectorXd>(weights.data(), weights.size());
            const double sum = w.sum();
            if (!(sum > 0.) || !std::isfinite(sum) || w.minCoeff() < 0.)
                throw std::invalid_argument("CASSCF requires finite nonnegative weights with a positive sum");
            return w / sum;
        }

        // Rotations within the same subspace are redundant. When the active
        // space is empty or full there is an additional redundant pair of blocks.
        OrbitalGradient rotationSpace(const ActiveSpace& s, int m)
        {
            OrbitalGradient result;
            std::vector<bool> fixed(m);
            for (int p : s.frozenOrbitals) fixed.at(p) = true;
            auto append = [&](const std::vector<int>& rows, const std::vector<int>& cols) {
                for (int t : rows)
                    for (int p : cols)
                        if (!fixed[t] && !fixed[p]) result.planes.emplace_back(t, p);
            };
            const int n = s.nAlpha + s.nBeta;
            if (n < 2 * static_cast<int>(s.active.size())) append(s.active, s.inactive);
            append(s.external, s.inactive);
            if (n > 0) append(s.external, s.active);
            result.values.resize(result.planes.size());
            return result;
        }

        CIDensity ensembleDensity(const CIResult& states, const VectorXd& weights,
            const std::atomic_bool* cancel)
        {
            CIDensity average;
            for (Index root = 0; root < weights.size(); ++root) {
                if (weights[root] == 0.) continue;
                checkCancel(cancel);
                auto density = ComputeCIDensity(states, static_cast<int>(root), static_cast<int>(root), true, cancel);
                if (!average.one.size()) {
                    average = std::move(density);
                    average.one *= weights[root];
                    average.pair *= weights[root];
                } else {
                    average.one += weights[root] * density.one;
                    average.pair += weights[root] * density.pair;
                }
            }
            return average;
        }

        OrbitalGradient pack(OrbitalGradient result, const MatrixXd& G)
        {
            // External columns of G vanish. Its antisymmetric part gives the
            // derivative for each independent rotation angle.
            for (Index z = 0; z < result.values.size(); ++z) {
                const auto [t, p] = result.planes[z];
                result.values[z] = 2. * (G(t,p) - G(p,t));
            }
            if (!result.values.allFinite()) throw std::runtime_error("Non-finite CASSCF orbital gradient");
            return result;
        }
    }

    static OrbitalGradient referenceGradient(const CIResult& states, const MatrixXd& hMO,
        const std::function<double(int,int,int,int)>& eri,
        const std::vector<double>& weights, const std::atomic_bool* cancel,
        VectorXd* fockDiagonal, VectorXd* activeOccupations)
    {
        checkCancel(cancel);
        if (!eri || hMO.rows() == 0 || hMO.rows() != hMO.cols() || !hMO.allFinite() ||
            hMO.rows() > (std::numeric_limits<int>::max)() || !hMO.isApprox(hMO.transpose(), 1.e-8))
            throw std::invalid_argument("Invalid CASSCF orbital Hamiltonian");
        const int m = static_cast<int>(hMO.rows());
        const auto& s = states.space;
        const int nc = static_cast<int>(s.inactive.size());
        ValidateActiveSpace(s, m, nc + s.nAlpha, nc + s.nBeta);
        const auto w = normalizedWeights(weights, states.coefficients.cols());
        auto result = rotationSpace(s, m);
        if (!result.values.size()) return result;

        const auto density = ensembleDensity(states, w, cancel);
        if (activeOccupations) *activeOccupations = density.one.diagonal();
        if (fockDiagonal) fockDiagonal->resize(m);
        const auto& active = s.active;
        const int k = static_cast<int>(active.size());
        MatrixXd G = MatrixXd::Zero(m, m);
        for (int t = 0; t < m; ++t) {
            checkCancel(cancel);
            // Contract only columns of the inactive Fock matrix needed in G.
            auto fc = [&](int p) {
                double value = hMO(t,p);
                for (int i : s.inactive) value += 2. * eri(t,p,i,i) - eri(t,i,i,p);
                return value;
            };
            auto fock = [&](int i) {
                double value = fc(i);
                for (int u = 0; u < k; ++u)
                    for (int v = 0; v < k; ++v)
                        value += density.one(u,v) * (eri(t,i,active[u],active[v])
                            - .5 * eri(t,active[u],i,active[v]));
                return value;
            };
            if (fockDiagonal) (*fockDiagonal)[t] = fock(t);
            for (int i : s.inactive) G(t,i) = 2. * fock(i);
            for (int v = 0; v < k; ++v) {
                checkCancel(cancel);
                const double one = fc(active[v]);
                for (int u = 0; u < k; ++u) G(t,active[u]) += one * density.one(u,v);
                for (int a = 0; a < k; ++a)
                    for (int b = 0; b < k; ++b) {
                        const double two = eri(t,active[v],active[a],active[b]);
                        for (int u = 0; u < k; ++u)
                            G(t,active[u]) += two * density.pair(u*k + v, a*k + b);
                    }
            }
        }
        return pack(std::move(result),G);
    }

    OrbitalGradient CASSCFGradient(const CIResult& states, const MatrixXd& hMO,
        const std::function<double(int,int,int,int)>& eri,
        const std::vector<double>& weights, const std::atomic_bool* cancel)
    {
        return referenceGradient(states,hMO,eri,weights,cancel,nullptr,nullptr);
    }

    namespace {
        struct Secant {
            VectorXd step, change;
            double rho;
        };

        // The objective follows energy-ordered roots. Use spare roots to detect
        // a competing assignment and shorten the step instead of silently
        // optimizing a state with different character. Inside a block of equal
        // weights only the spanned space matters (including exact degeneracies).
        bool continuous(const HartreeFockAlgorithm& hf, const CIResult& previous,
            const CIResult& trial, const VectorXd& w, double threshold, size_t budget, size_t& workspace)
        {
            if (threshold==0.) return true;
            const auto occupied = CI::checkedBytes(sizeof(double)*(40.*trial.orbitalsAO.size()
                + previous.coefficients.size() + trial.coefficients.size()
                + double(previous.coefficients.rows())*w.size()),budget-1);
            // A zero-weight root can change spin or character freely. Keep
            // its original energy slot, but exclude it from the assignment.
            std::vector<Index> active;
            for (Index i=0; i<w.size(); ++i)
                if (w[i]>0.) active.push_back(i);
            const auto count = static_cast<Index>(active.size());
            CIResult targets;
            targets.space = previous.space;
            targets.orbitalsAO = previous.orbitalsAO;
            targets.coefficients.resize(previous.coefficients.rows(),count);
            targets.spinSquared.resize(count);
            VectorXd weights(count);
            for (Index i=0; i<count; ++i) {
                targets.coefficients.col(i) = previous.coefficients.col(active[i]);
                targets.spinSquared[i] = previous.spinSquared[active[i]];
                weights[i] = w[active[i]];
            }
            for (double spin : targets.spinSquared) {
                if (((trial.spinSquared.array()-spin).abs()<1.e-5).count() <
                    ((targets.spinSquared.array()-spin).abs()<1.e-5).count()) return false;
            }
            const auto match = MatchCIStates(targets,trial,hf.GetOverlapMatrix().matrix,
                &hf.terminate,budget-occupied);
            workspace = (std::max)(workspace,occupied+match.workspaceEstimate);
            workspace = (std::max)(workspace,CI::checkedBytes(occupied+sizeof(double)*
                (match.overlaps.size()+5.*w.size()*w.size()),budget));
            MatrixXd block(count,count);
            for (Index i=0; i<count; ++i) {
                const int j = match.current[i];
                if (j>=w.size() || weights[i]!=w[j]) return false;
                block.col(i) = match.overlaps.col(active[i]);
            }
            return CIEnsembleOverlap(block,weights)>=threshold;
        }

        // L-BFGS only stores accepted displacement-gradient pairs, in the same
        // labelled moving MO frame. Do not canonicalize inside the search.
        VectorXd direction(const VectorXd& gradient, const VectorXd& inverse,
            const std::vector<Secant>& history)
        {
            VectorXd d = gradient;
            std::vector<double> alpha(history.size());
            for (size_t j = history.size(); j-- > 0;) {
                const auto& h = history[j];
                alpha[j] = h.rho * h.step.dot(d);
                d -= alpha[j] * h.change;
            }
            d.array() *= inverse.array();
            if (!history.empty()) {
                const auto& h = history.back();
                d *= 1. / (h.rho * (inverse.array()*h.change.array().square()).sum());
            }
            for (size_t j = 0; j < history.size(); ++j) {
                const auto& h = history[j];
                d += (alpha[j] - h.rho * h.change.dot(d)) * h.step;
            }
            return -d;
        }

        MatrixXd rotate(const MatrixXd& c, const OrbitalGradient& gradient, const VectorXd& step)
        {
            const Index m = c.cols();
            MatrixXd skew = MatrixXd::Zero(m,m);
            for (Index i = 0; i < step.size(); ++i) {
                const auto [t,p] = gradient.planes[i];
                skew(t,p) = step[i];
                skew(p,t) = -step[i];
            }
            // The step cap bounds ||skew||_F by sqrt(2)/2. Evaluating exp(skew)
            // by its short power series preserves orthogonality to roundoff.
            MatrixXd rotation = MatrixXd::Identity(m,m);
            MatrixXd term = rotation;
            for (int j = 1; j <= 20; ++j) {
                term = (term * skew / j).eval();
                rotation += term;
                if (term.squaredNorm() < 1.e-34) break;
            }
            return c * rotation;
        }

        // Independent-particle curvature in each rotation plane. Rotations
        // involving core orbitals can be orders of magnitude stiffer than
        // rotations of a weakly occupied active orbital into a virtual one.
        // Bound the inverse for nearly redundant or inverted orbital pairs.
        VectorXd preconditioner(const ActiveSpace& s, const OrbitalGradient& g,
            const VectorXd& eps, const VectorXd& activeOccupations)
        {
            VectorXd occ = VectorXd::Zero(eps.size());
            for (int i : s.inactive) occ[i] = 2.;
            for (Index i=0; i<activeOccupations.size(); ++i)
                occ[s.active[i]] = activeOccupations[i];
            VectorXd inverse(g.values.size());
            for (Index i=0; i<inverse.size(); ++i) {
                const auto [t,p] = g.planes[i];
                inverse[i] = 1. / (std::max)(.01, 2.*std::abs((occ[p]-occ[t])*(eps[t]-eps[p])));
            }
            return inverse;
        }

        OrbitalGradient derivative(const HartreeFockAlgorithm& hf, const CIResult& result,
            const std::vector<double>& weights, const CIRequest& request, size_t& workspace,
            VectorXd& inverse)
        {
            const auto& c = result.orbitalsAO;
            const int m = static_cast<int>(c.cols()), k = static_cast<int>(result.space.active.size());
            auto planes = rotationSpace(result.space,m);
            if (planes.planes.empty()) return {};
            const auto budget = CIWorkspaceLimit(request);
            // Account for rotation history, accepted and trial CI vectors,
            // both state densities, the density tiles and excitation links.
            const double base = sizeof(double)*(40.*m*m + 2.*result.coefficients.size());
            const double rdm = sizeof(double)*(double(k)*k*k*k + double(k)*k);
            const double density = CI::densityWorkspace(result.space,true) + rdm;
            checkCancel(&hf.terminate);
            VectorXd eps;
            if (request.selective) {
                const auto transform = CI::selectiveFockWorkspace(m,k);
                const double peak = base + (std::max)(density,double(transform)+rdm);
                workspace = (std::max)(workspace,CI::checkedBytes(peak,budget));
                const auto average = ensembleDensity(result,
                    normalizedWeights(weights,result.coefficients.cols()),&hf.terminate);
                const auto G = CI::selectiveFock(hf,c,result.space,average,transform,&eps);
                inverse = preconditioner(result.space,planes,eps,average.one.diagonal());
                return pack(std::move(planes),G);
            }
            // Reference transform retains packed MO ERIs while building the RDM.
            const double pairs = .5*m*(m+1.);
            const double packed = sizeof(double)*pairs*(pairs+1.)/2.;
            const double peak = base + packed + (std::max)(density,sizeof(double)*pairs*pairs);
            workspace = (std::max)(workspace,CI::checkedBytes(peak,budget));
            const auto eri = hf.integralsRepository.TransformSpatialIntegrals(c);
            const MatrixXd h = c.transpose()*hf.h*c;
            VectorXd occupations;
            auto g = referenceGradient(result,h,eri,weights,&hf.terminate,&eps,&occupations);
            inverse = preconditioner(result.space,g,eps,occupations);
            return g;
        }
    }

    CIResult CalculateCASSCF(const HartreeFockAlgorithm& hf, const CIRequest& request,
        const CASSCFOptions& options)
    {
        checkCancel(&hf.terminate);
        auto positive = [](double x) { return x > 0. && std::isfinite(x); };
        if (request.stateCount < 0 || !positive(options.gradientTolerance) ||
            !positive(options.energyTolerance) || !positive(options.initialStep) ||
            options.initialStep > .5 || !(options.minimumOverlap >= 0. && options.minimumOverlap <= 1.) ||
            options.maxIterations <= 0 || options.maxBacktracks < 0)
            throw std::invalid_argument("Invalid CASSCF convergence or step controls");
        const auto weights = normalizedWeights(options.weights, request.stateCount ?
            request.stateCount : (std::numeric_limits<int>::max)());
        CIRequest inner = request;
        inner.stateCount = static_cast<int>(weights.size());
        inner.wantTransitionMoments = false;
        CIRequest candidates = inner;
        if (options.minimumOverlap>0. && candidates.stateCount<=(std::numeric_limits<int>::max)()-2)
            candidates.stateCount += 2;
        int products = 0, restarts = 0;
        const auto budget = CIWorkspaceLimit(request);
        size_t workspace = 0;
        auto solve = [&](const MatrixXd& c, CIRequest req, size_t retained = 0) {
            req.workspaceBytes = budget-retained;
            auto result = CalculateCASCI(hf,req,c);
            checkCancel(&hf.terminate);
            if (result.totalHartree.size() < weights.size())
                throw std::invalid_argument("CASSCF has fewer states than requested weights");
            if (!result.residualNorm.allFinite() || result.residualNorm.maxCoeff() > req.residualTolerance)
                throw std::runtime_error("CASSCF requires converged CI roots");
            result.objective = weights.dot(result.totalHartree.head(weights.size()));
            if (!std::isfinite(result.objective)) throw std::runtime_error("Non-finite CASSCF objective");
            products += result.products;
            restarts += result.restarts;
            workspace = (std::max)(workspace,retained+result.workspaceEstimate);
            return result;
        };

        auto state = solve(options.initialOrbitals,inner);
        VectorXd inverse;
        auto g = derivative(hf,state,options.weights,request,workspace,inverse);
        std::vector<Secant> history;
        std::vector<double> energies{state.objective};
        int rejected = 0;
        for (int iter = 0; ; ++iter) {
            checkCancel(&hf.terminate);
            const double norm = g.values.norm();
            // Trial solves must share the per-worker budget with the previous
            // accepted state, rotation workspace and L-BFGS memory.
            const auto retained = CI::checkedBytes(sizeof(double)*
                ((g.values.size() ? 40. : 1.)*state.orbitalsAO.size() + state.coefficients.size()
                    + state.naturalOccupations.size() + 4.*state.coefficients.cols() + energies.size()),budget-1);
            if (norm < options.gradientTolerance && (iter == 0 || norm == 0. ||
                std::abs(energies[iter]-energies[iter-1]) < options.energyTolerance)) {
                // A fresh solve confirms the same stationary energy even for
                // a zero-dimensional orbital space or a large final step.
                auto final = solve(state.orbitalsAO,request,retained);
                if (std::abs(state.objective-final.objective) > options.energyTolerance)
                    throw std::runtime_error("CASSCF final state selection changed the objective");
                final.iterations = final.acceptedSteps = iter;
                final.rejectedSteps = rejected;
                final.gradientNorm = norm;
                final.orbitalTolerance = options.gradientTolerance;
                final.optimizedWeights.assign(weights.data(),weights.data()+weights.size());
                final.objectiveHistory = std::move(energies);
                final.workspaceEstimate = workspace;
                final.products = products;
                final.restarts = restarts;
                return final;
            }
            if (iter == options.maxIterations)
                throw std::runtime_error("CASSCF orbital iterations did not converge");

            bool accepted = false;
            for (;;) {
                VectorXd step = direction(g.values,inverse,history);
                if (!step.allFinite() || step.dot(g.values) >= 0.) {
                    history.clear();
                    step = -g.values;
                }
                const double length = step.norm();
                if (length > options.initialStep) step *= options.initialStep / length;

                for (int attempt = 0; attempt <= options.maxBacktracks; ++attempt, step *= .5) {
                    checkCancel(&hf.terminate);
                    // Every rejected point is discarded. Rebuild the next trial
                    // from the last accepted orbitals, never from a rejected step.
                    CIResult trial;
                    try {
                        trial = solve(rotate(state.orbitalsAO,g,step),candidates,retained);
                    } catch (const std::runtime_error&) {
                        // Failed CI convergence on a trial is recoverable. Input
                        // and workspace errors, or cancellation, still propagate.
                        checkCancel(&hf.terminate);
                        if (attempt==options.maxBacktracks && history.empty()) throw;
                        ++rejected;
                        continue;
                    }
                    // Summing a large inactive energy and diagonalizing the
                    // CAS Hamiltonian limits the last resolvable decrease.
                    const double roundoff = 32.*std::numeric_limits<double>::epsilon()*
                        (std::max)(1.,std::abs(state.objective));
                    const double delta = trial.objective-state.objective;
                    if (delta > 1.e-4 * g.values.dot(step) + roundoff ||
                        !continuous(hf,state,trial,weights,options.minimumOverlap,budget,workspace)) {
                        ++rejected;
                        continue;
                    }
                    VectorXd nextInverse;
                    auto next = derivative(hf,trial,options.weights,request,workspace,nextInverse);
                    if (delta >= 0. && next.values.norm() >= norm) {
                        ++rejected;
                        continue;
                    }
                    VectorXd y = next.values - g.values;
                    const double curvature = step.dot(y);
                    if (curvature > 1.e-10 * step.norm() * y.norm()) {
                        if (history.size() == 8) history.erase(history.begin());
                        history.push_back({step,std::move(y),1. / curvature});
                    } else history.clear();
                    state = std::move(trial);
                    g = std::move(next);
                    inverse = std::move(nextInverse);
                    energies.push_back(state.objective);
                    accepted = true;
                    break;
                }
                if (accepted) break;
                if (history.empty()) throw std::runtime_error("CASSCF orbital line search failed");
                history.clear(); // retry a scaled steepest-descent direction once
            }
        }
    }
}
