#include "RelativityDetail.h"
#include "CIDetail.h"
#include "CITracking.h"
#include "CISRoots.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>

namespace HartreeFock {
    using Eigen::MatrixXcd;
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    using Complex = std::complex<double>;
    using RelativityDetail::twiceSpin;

    namespace {
        std::size_t limit(const SpinOrbitOptions& options)
        {
            if (!(options.degeneracyHartree >= 0.) || !std::isfinite(options.degeneracyHartree) ||
                !(options.clusterHartree >= 0.) || !std::isfinite(options.clusterHartree) ||
                options.cisRootsPerSpin < 0)
                throw std::invalid_argument("Invalid spin-orbit state selection or tolerance");
            return options.workspaceBytes ? options.workspaceBytes : CIWorkspaceLimit({});
        }

        // Include inputs, transformed properties, eigensolver scratch, parent
        // weights, and all N(N-1)/2 lines, even for a sparse input spectrum.
        std::size_t preflight(const SpinOrbitOptions& options, double n, double extra = 0.)
        {
            if (n < 1. || n > (std::numeric_limits<int>::max)())
                throw std::length_error("Invalid spin-orbit manifold size");
            return CI::checkedBytes(extra + 384.*n*n + 256.*n,limit(options));
        }

        void validateComponents(const SpinFreeManifold& in)
        {
            const int n = static_cast<int>(in.components.size());
            std::vector<std::set<int>> projections(n);
            std::vector<SpinComponent> representative(n);
            for (const auto& c : in.components) {
                if (c.parent < 0 || c.parent >= n || !std::isfinite(c.totalHartree) ||
                    c.twiceSpin < 0 || c.twiceSpin >= n ||
                    c.twiceSpin%2 != in.components.front().twiceSpin%2 ||
                    c.twiceProjection < -c.twiceSpin ||
                    c.twiceProjection > c.twiceSpin || (c.twiceProjection-c.twiceSpin)%2)
                    throw std::invalid_argument("Invalid spin or magnetic projection");
                auto& group = projections[c.parent];
                auto& parent = representative[c.parent];
                if (group.empty()) parent = c;
                if (c.twiceSpin != parent.twiceSpin || c.totalHartree != parent.totalHartree ||
                    !group.insert(c.twiceProjection).second)
                    throw std::invalid_argument("Inconsistent spin multiplet");
            }
            for (int i = 0; i < n; ++i)
                if (!projections[i].empty() && int(projections[i].size()) != representative[i].twiceSpin+1)
                    throw std::invalid_argument("Incomplete spin multiplet");
        }

        double population(const SpinOrbitResult& result, const SpinOrbitLine& line, bool emission)
        {
            const int i = emission ? line.upperState : line.lowerState;
            if (line.lowerState < 0 || line.lowerState >= line.upperState ||
                line.upperState >= result.totalHartree.size())
                throw std::invalid_argument("SOC transition requires valid, ordered lower and upper states");
            if (!(line.energy > 0.) || !std::isfinite(line.energy))
                throw std::invalid_argument("SOC transition requires a finite positive photon energy");
            if (result.populations.size() != std::size_t(result.totalHartree.size()) ||
                !(result.populations[i] >= 0.) || !std::isfinite(result.populations[i]))
                throw std::invalid_argument("Invalid resolved sublevel population");
            return result.populations[i];
        }

        // A chain of unresolved adjacent gaps forms one group. Use the same
        // partition for excluded intra-group lines and all population models.
        VectorXd groupEnergies(const VectorXd& energies,double tolerance)
        {
            if (!energies.size() || !energies.allFinite() ||
                !(tolerance >= 0.) || !std::isfinite(tolerance))
                throw std::invalid_argument("Invalid sublevel energies or degeneracy threshold");
            std::vector<Eigen::Index> order(energies.size());
            std::iota(order.begin(),order.end(),Eigen::Index(0));
            std::sort(order.begin(),order.end(),[&](auto i,auto j){return energies[i]<energies[j];});
            VectorXd result(energies.size());
            double first = energies[order.front()], previous = first;
            for (auto i : order) {
                if (energies[i]-previous > tolerance) first=energies[i];
                result[i]=first;
                previous=energies[i];
            }
            return result;
        }
    }

    double SpinOrbitLine::getDipoleStrength() const
    {
        double strength = 0.;
        for (const auto& z : transitionDipole) strength += std::norm(z);
        return strength;
    }

    double SpinOrbitLine::getOscillatorStrength() const
    {
        return (2./3.) * energy * getDipoleStrength();
    }

    double SpinOrbitLine::getEinsteinA() const
    {
        return 3.213001165e10 * energy * energy * getOscillatorStrength();
    }

    double SpinOrbitResult::getAbsorptionWeight(const SpinOrbitLine& line) const
    {
        return population(*this,line,false)*line.getOscillatorStrength();
    }

    double SpinOrbitResult::getPhotonRate(const SpinOrbitLine& line) const
    {
        return population(*this,line,true)*line.getEinsteinA();
    }

    double SpinOrbitResult::getEmittedPowerHartreePerSecond(const SpinOrbitLine& line) const
    {
        return line.energy*getPhotonRate(line);
    }

    double SpinOrbitResult::excitationEnergy(int i) const
    {
        if (i < 0 || i >= totalHartree.size())
            throw std::invalid_argument("Invalid mixed-state index");
        const double difference = totalHartree[i]-totalHartree[0];
        if (!std::isfinite(difference)) throw std::invalid_argument("Non-finite mixed-state energy");
        const double rounding = 4.*std::numeric_limits<double>::epsilon()*
            (std::max)(std::abs(totalHartree[0]),std::abs(totalHartree[i]));
        if (excitationHartree.size()==totalHartree.size() && excitationHartree[0]==0. &&
            std::abs(difference-excitationHartree[i]) <= rounding)
            return excitationHartree[i];
        return difference;
    }

    void SpinOrbitResult::setBoltzmannPopulations(double temperatureK)
    {
        const double kT = BoltzmannHartreePerK*temperatureK;
        if (!(kT > 0.) || !std::isfinite(kT) || !totalHartree.size() || !totalHartree.allFinite() ||
            totalHartree.size() > (std::numeric_limits<int>::max)())
            throw std::invalid_argument("Specify finite sublevel energies and positive temperature");
        VectorXd gaps(totalHartree.size());
        for (int j = 0; j < gaps.size(); ++j) gaps[j]=excitationEnergy(j);
        const auto levels = groupEnergies(gaps,degeneracyHartree);
        const double base = levels.minCoeff();
        populations.resize(totalHartree.size());
        double sum = 0.;
        for (int j = 0; j < totalHartree.size(); ++j)
            sum += populations[j] = std::exp(-(levels[j]-base)/kT);
        for (auto& p : populations) p /= sum;
    }

    SpinOrbitResult InteractSpinStates(SpinFreeManifold states, const SpinOrbitOptions& options,
        const std::atomic_bool* cancel)
    {
        CI::check(cancel);
        SpinOrbitResult out;
        out.workspaceEstimate = preflight(options,double(states.components.size()));
        validateComponents(states);
        const int n = static_cast<int>(states.components.size());
        auto hermitian = [&](MatrixXcd& a) {
            if (a.rows() != n || a.cols() != n || !a.allFinite())
                throw std::invalid_argument("Invalid state-interaction matrix");
            const double norm = a.norm();
            const double error = (a-a.adjoint()).norm()/(std::max)(1.,norm);
            if (!std::isfinite(norm) || !(error <= 1.e-11))
                throw std::invalid_argument("State-interaction operator is not Hermitian");
            out.hermiticityResidual = (std::max)(out.hermiticityResidual,error);
            a = (.5*a+.5*a.adjoint()).eval();
        };
        hermitian(states.spinOrbit);
        for (auto& mu : states.dipoles) {
            hermitian(mu);
            // Electric dipoles conserve both S and Ms in this spin-free
            // basis. Remove only roundoff on symmetry-forbidden elements.
            const double tolerance = 1.e-8*(1.+mu.cwiseAbs().maxCoeff());
            for (int i = 0; i < n; ++i) for (int j = 0; j < i; ++j) {
                const auto& a = states.components[i];
                const auto& b = states.components[j];
                if (a.twiceSpin == b.twiceSpin && a.twiceProjection == b.twiceProjection) continue;
                if (std::abs(mu(i,j)) > tolerance)
                    throw std::invalid_argument("Spin-free dipole changes spin or spin projection");
                mu(i,j) = mu(j,i) = 0.;
            }
        }
        const double base = states.components.front().totalHartree;
        MatrixXcd h = states.spinOrbit;
        int parents = 0;
        for (int i = 0; i < n; ++i) {
            h(i,i) += states.components[i].totalHartree-base;
            parents = (std::max)(parents,states.components[i].parent+1);
        }
        if (!h.allFinite()) throw std::invalid_argument("Non-finite shifted SOC Hamiltonian");
        CI::check(cancel);
        Eigen::SelfAdjointEigenSolver<MatrixXcd> solve(h);
        CI::check(cancel);
        if (solve.info() != Eigen::Success || !solve.eigenvalues().allFinite() ||
            !solve.eigenvectors().allFinite())
            throw std::runtime_error("Spin-orbit diagonalization failed");
        const VectorXd& eigen = solve.eigenvalues();
        auto& u = out.mixing;
        u = solve.eigenvectors();
        out.eigenpairResidual = (h*u-u*eigen.asDiagonal()).norm()/(std::max)(1.,h.norm());
        if (!(out.eigenpairResidual <= 1.e-11) || !(u.adjoint()*u).isIdentity(1.e-11))
            throw std::runtime_error("Spin-orbit eigenpair or unitarity check failed");
        out.totalHartree = eigen.array()+base;
        if (!out.totalHartree.allFinite()) throw std::runtime_error("Non-finite SOC total energies");
        out.excitationHartree = eigen.array()-eigen[0];
        out.degeneracyHartree = options.degeneracyHartree;
        out.parentWeights = MatrixXd::Zero(parents,n);
        for (int i = 0; i < n; ++i)
            out.parentWeights.row(states.components[i].parent) += u.row(i).cwiseAbs2();
        for (int b = 0; b < 3; ++b) {
            CI::check(cancel);
            out.dipoles[b] = u.adjoint()*states.dipoles[b]*u;
            hermitian(out.dipoles[b]);
        }
        const auto levels = groupEnergies(out.excitationHartree,options.degeneracyHartree);
        const int ground = static_cast<int>((levels.array() == 0.).count());
        out.populations.assign(n,0.);
        std::fill_n(out.populations.begin(),ground,1./ground);
        out.lines.reserve(std::size_t(n)*(n-1)/2);
        for (int i = 0; i < n; ++i) {
            CI::check(cancel);
            for (int j = i+1; j < n; ++j) {
                const double gap = eigen[j]-eigen[i];
                if (levels[i] == levels[j]) continue;
                SpinOrbitLine line{i,j,gap,{}};
                for (int b = 0; b < 3; ++b) line.transitionDipole[b] = out.dipoles[b](i,j);
                if (!std::isfinite(line.getEinsteinA())) throw std::runtime_error("Non-finite SOC rate");
                out.lines.push_back(line);
            }
        }
        std::stable_sort(out.lines.begin(),out.lines.end(),
            [](const auto& a, const auto& b) { return a.energy < b.energy; });
        out.parents = std::move(states);
        CI::check(cancel);
        return out;
    }

    namespace {
        using Occ = std::vector<int>;
        using Expansion = std::map<Occ,double>;
        using Coefficients = std::vector<std::pair<int,double>>;

        // A sparse determinant index is shared by the CI and CIS paths. The
        // latter visits only the reference and the spin-complete singles.
        // All occupations are active-space slots, alpha before beta. Closed
        // pairs are factored out in the same order for every spin projection.
        struct States {
            int k;
            CI::Stop stop;
            std::vector<SpinComponent> components;
            std::map<Occ,Coefficients> rows;

            void append(const Expansion& x, SpinComponent label)
            {
                const int i = static_cast<int>(components.size());
                components.push_back(label);
                for (const auto& [d,value] : x)
                    if (value != 0.) rows[d].emplace_back(i,value);
            }

            Expansion ladder(const Expansion& x, int sign, double factor) const
            {
                Expansion y;
                for (const auto& [d,value] : x) {
                    CI::check(stop);
                    for (int q : d) {
                        if ((q >= k) != (sign > 0)) continue;
                        auto e = d;
                        const int remove = CI::act(e,q,false);
                        const int create = CI::act(e,q-sign*k,true);
                        if (create) y[e] += value*(remove*create)/factor;
                    }
                }
                double norm = 0.;
                for (const auto& item : y) norm += item.second*item.second;
                if (!(std::abs(norm-1.) < 1.e-8))
                    throw std::runtime_error("Incorrect spin ladder norm");
                return y;
            }

            void multiplet(const Expansion& parent, SpinComponent label)
            {
                const int t = label.twiceSpin;
                append(parent,label);
                for (int sign : {-1,1}) {
                    auto component = label;
                    Expansion x;
                    while (component.twiceProjection != sign*t) {
                        const double m = component.twiceProjection;
                        const double factor = .5*std::sqrt(t*(t+2.)-m*(m+2*sign));
                        x = ladder(x.empty() ? parent : x,sign,factor);
                        component.twiceProjection += 2*sign;
                        append(x,component);
                    }
                }
            }
        };

        SpinOrbitResult contract(const HartreeFockAlgorithm& hf, const MatrixXd& c,
            const ActiveSpace& s, const States& states, const SpinOrbitOptions& options,
            std::size_t workspace)
        {
            const auto* mol = hf.integralsRepository.getMolecule();
            const int n = static_cast<int>(states.components.size()), k = states.k;
            auto integrals = CalculateSpinOrbitIntegrals(*mol,options,states.stop);
            const auto& position = hf.GetMomentMatrix();
            const MatrixXd* axes[] = {&position.matrix,&position.matrixY,&position.matrixZ};
            const auto nu = hf.GetNuclearMoment();
            double fixed[] = {nu.X,nu.Y,nu.Z};
            MatrixXd active(c.rows(),k);
            for (int i = 0; i < k; ++i) active.col(i) = c.col(s.active[i]);
            std::array<MatrixXd,3> K, mu;
            SpinFreeManifold block;
            block.components = states.components;
            block.spinOrbit = MatrixXcd::Zero(n,n);
            for (int b = 0; b < 3; ++b) {
                K[b] = active.transpose()*integrals.K[b]*active;
                mu[b] = -active.transpose()*(*axes[b])*active;
                for (int i : s.inactive) fixed[b] -= 2.*c.col(i).dot((*axes[b])*c.col(i));
                block.dipoles[b] = fixed[b]*MatrixXcd::Identity(n,n);
            }
            MatrixXd gram = MatrixXd::Zero(n,n);
            constexpr double factor = fineStructureConstant*fineStructureConstant/4.;
            for (const auto& [d,ket] : states.rows) {
                CI::check(states.stop);
                for (auto [i,left] : ket) for (auto [j,right] : ket) gram(i,j) += left*right;
                for (int q : d) {
                    CI::check(states.stop);
                    auto deleted = d;
                    const int remove = CI::act(deleted,q,false);
                    for (int p = 0; p < 2*k; ++p) {
                        auto e = deleted;
                        const int create = CI::act(e,p,true);
                        if (!create) continue;
                        const auto bra = states.rows.find(e);
                        if (bra == states.rows.end()) continue;
                        const int a = p%k, b = q%k;
                        const bool alpha = p < k, diagonalSpin = alpha == (q < k);
                        // -i K dot sigma in alpha,beta order, times alpha_fs^2/4.
                        const Complex so = factor*(diagonalSpin
                            ? Complex(0.,alpha ? -K[2](a,b) : K[2](a,b))
                            : Complex(alpha ? -K[1](a,b) : K[1](a,b),-K[0](a,b)));
                        for (auto [i,left] : bra->second) for (auto [j,right] : ket) {
                            const double weight = remove*create*left*right;
                            block.spinOrbit(i,j) += weight*so;
                            if (diagonalSpin) for (int axis = 0; axis < 3; ++axis)
                                block.dipoles[axis](i,j) += weight*mu[axis](a,b);
                        }
                    }
                }
            }
            if (!gram.isIdentity(1.e-8)) throw std::runtime_error("Nonorthogonal spin components");
            auto out = InteractSpinStates(std::move(block),options,states.stop);
            out.reference = Spectral::ElectronicSpectrum::captureReference(hf);
            out.charges = std::move(integrals.charges);
            out.chargeSource = std::move(integrals.source);
            out.workspaceEstimate = workspace;
            return out;
        }

        int completeWindow(const VectorXd& energies, int count, double threshold)
        {
            const int n = static_cast<int>(energies.size());
            if (!count || count >= n) return n;
            while (count < n && energies[count]-energies[count-1] <= threshold) ++count;
            return count;
        }

        SpinOrbitResult fromCI(const HartreeFockAlgorithm& hf, const CIResult& result,
            int count, const SpinOrbitOptions& options)
        {
            if (count < 1 || count > result.totalHartree.size())
                throw std::invalid_argument("Invalid CI parent count");
            preflight(options,count);
            RelativityDetail::validateParent(hf,result,limit(options));
            const auto& s = result.space;
            const int m = hf.numberOfOrbitals, k = static_cast<int>(s.active.size());
            const int ne = s.nAlpha+s.nBeta, ms = s.nAlpha-s.nBeta;
            double components = 0., entries = 0.;
            for (int i = 0; i < count; ++i) {
                const int spin = twiceSpin(result.spinSquared[i],s);
                components += spin+1.;
                for (int t = -spin; t <= spin; t += 2)
                    entries += double(CIDimension(k,(ne+t)/2,(ne-t)/2));
            }
            const auto workspace = preflight(options,components,128.*m*m + CI::densityWorkspace(s,false) +
                entries*(160.+4.*ne) + result.coefficients.rows()*(384.+16.*ne));
            States states{k,&hf.terminate};
            CI::Space space(s,states.stop);
            for (int i = 0; i < count; ++i) {
                CI::check(states.stop);
                const auto x = result.coefficients.col(i);
                if (!((CI::spinAction(space,x)-result.spinSquared[i]*x).norm() <= 1.e-7))
                    throw std::invalid_argument("CI parent is not an eigenstate of S squared");
                Expansion root;
                for (Eigen::Index j = 0; j < space.dim; ++j) {
                    if (!(j%4096)) CI::check(states.stop);
                    if (x[j] != 0.) root.emplace(space.determinant(j),x[j]);
                }
                states.multiplet(root,{i,twiceSpin(result.spinSquared[i],s),ms,result.totalHartree[i]});
            }
            return contract(hf,result.orbitalsAO,s,states,options,workspace);
        }
    }

    SpinOrbitResult CalculateSpinOrbit(const HartreeFockAlgorithm& hf, const CIResult& result,
        const SpinOrbitOptions& options)
    {
        return fromCI(hf,result,static_cast<int>(result.totalHartree.size()),options);
    }

    SpinOrbitResult CalculateSpinOrbit(HartreeFockAlgorithm& hf, PostHFMethod method,
        const CISettings& settings, int count, const SpinOrbitOptions& options)
    {
        return RelativityDetail::spinOrbitCI(hf,method,settings,count,options,nullptr);
    }

    void RelativityDetail::preflightSpinOrbitCI(int orbitals, const CISize& size, int count,
        const SpinOrbitOptions& options)
    {
        if (size.spinStates > std::size_t((std::numeric_limits<int>::max)()))
            throw std::length_error("SOC parent count exceeds CI limits");
        if (count < 0 || count > static_cast<int>(size.spinStates))
            throw std::invalid_argument("Invalid number of spin-orbit parents requested");
        auto budget=options;
        budget.workspaceBytes=(std::min)(size.workspaceLimit,limit(options));
        const double ne=size.activeElectrons, roots=count ? count : static_cast<int>(size.spinStates);
        const double entries=size.determinants*(384.+16.*ne+roots*(160.+4.*ne));
        preflight(budget,roots*(1+size.activeElectrons%2),128.*orbitals*orbitals+entries);
    }

    SpinOrbitResult RelativityDetail::spinOrbitCI(HartreeFockAlgorithm& hf, PostHFMethod method,
        const CISettings& settings, int count, const SpinOrbitOptions& options, TripletMatch* match)
    {
        CI::check(&hf.terminate);
        const auto* mol = hf.integralsRepository.getMolecule();
        if (!mol || !hf.converged || !IsCI(method) || CorrectCAS(method,settings) || count < 0 ||
            hf.numberOfOrbitals <= 0 || mol->alphaElectrons > unsigned(hf.numberOfOrbitals) ||
            mol->betaElectrons > unsigned(hf.numberOfOrbitals))
            throw std::invalid_argument("SOC requires a converged reference and uncorrected CI parents");
        if (std::abs(int(mol->alphaElectrons)-int(mol->betaElectrons)) > 1)
            throw std::invalid_argument("Use the minimum absolute spin projection to include all multiplicities");
        auto ci = settings;
        ci.twiceSpin = CISettings::allSpins;
        const auto size = PreviewCI(method,ci,hf.numberOfOrbitals,mol->alphaElectrons,mol->betaElectrons);
        auto budget = options;
        budget.workspaceBytes = (std::min)(size.workspaceLimit,limit(options));
        if (count && method == PostHFMethod::CASSCF)
            count = (std::max)(count,static_cast<int>(ci.weights.size()));
        // Bound the determinant expansion and minimum number of magnetic
        // components before solving CI, then check the actual spins in fromCI.
        preflightSpinOrbitCI(hf.numberOfOrbitals,size,count,budget);
        const int maximum = static_cast<int>(size.spinStates);
        int window = count && count < maximum ? count+1 : maximum;
        for (;;) {
            CI::check(&hf.terminate);
            CIResult result;
            if (match) {
                // Regenerate the whole all-spin manifold in the emitting
                // frame, including any inactive pairs. This also covers
                // FCI, whose retained active space includes every orbital.
                CIRequest r;
                r.space=match->triplet.space;
                r.workspaceBytes=size.workspaceLimit;
                r.stateCount=window;
                result=CalculateCASCI(hf,r,match->triplet.orbitalsAO);
            } else result = CalculateCIParents(hf,method,ci,window);
            const int take = completeWindow(result.totalHartree,count,options.clusterHartree);
            if (take < window || window == maximum) {
                if (match) {
                    // The guard eigenvalue can test isolation, but cannot
                    // stand in for an emitter outside the retained window.
                    const auto identify=[&](const CIResult& previous,int spin,double& overlap) {
                        if (previous.spinSquared.size()!=1 ||
                            twiceSpin(previous.spinSquared[0],previous.space)!=spin)
                            throw std::invalid_argument("Invalid spin of the retained phosphorescence parent.");
                        int first=-1;
                        for (int i=0;i<take;++i)
                            if (twiceSpin(result.spinSquared[i],result.space)==spin) {first=i;break;}
                        if (first<0)
                            throw std::runtime_error("Missing S0 or T1 parent. Increase the SOC parent count.");
                        auto id=MatchCIStates(previous,result,hf.GetOverlapMatrix().matrix,
                            &hf.terminate,budget.workspaceBytes);
                        overlap=std::abs(id.overlaps(0,first));
                        if (id.ambiguous[0] || id.current[0]!=first || overlap<1.-1.e-6 ||
                            id.activeOverlap<1.-1.e-6 || id.inactiveOverlap<1.-1.e-6 ||
                            std::abs(previous.totalHartree[0]-result.totalHartree[first])>1.e-7)
                            throw std::runtime_error("Ambiguous SOC parent match at the triplet minimum. Check orbital and state selection.");
                        return first;
                    };
                    const int lower=identify(match->singlet,0,match->singletOverlap);
                    match->parent=identify(match->triplet,2,match->tripletOverlap);
                    if (lower!=0 || result.totalHartree[1]-result.totalHartree[0]<=1.e-8)
                        throw std::runtime_error("The singlet is not an isolated ground state at the emitting geometry.");
                }
                return fromCI(hf,result,take,budget);
            }
            preflightSpinOrbitCI(hf.numberOfOrbitals,size,take,budget);
            window += (std::min)(window,maximum-window);
        }
    }

    ActiveSpace RelativityDetail::cisSpace(int orbitals,int occupied)
    {
        if (occupied <= 0 || occupied >= orbitals)
            throw std::invalid_argument("CIS SOC requires occupied and virtual orbitals");
        ActiveSpace s;
        s.nAlpha = s.nBeta = occupied;
        s.active.resize(orbitals);
        std::iota(s.active.begin(),s.active.end(),0);
        return s;
    }

    SpinOrbitResult CalculateCISSpinOrbit(const RestrictedHartreeFock& hf, const SpinOrbitOptions& options)
    {
        CI::check(&hf.terminate);
        Spectral::ExcitationLimits{options.cisRootsPerSpin,0.,options.cisAlgorithm}.validate();
        const auto budget = limit(options);
        const auto* mol = hf.integralsRepository.getMolecule();
        if (!mol) throw std::invalid_argument("Missing CIS SOC reference");
        // The derivative kernels cache Boys tables by argument. Bound their
        // number by unordered primitive pairs times nuclear centers, allowing
        // for the map nodes, vectors and the nuclear recurrence matrices.
        const double primitives = mol->CountNumberOfGaussians();
        const double order = 1.+mol->GetMaxAngularMomentum();
        auto cartesian = [](double l) { return (l+1.)*(l+2.)*(l+3.)/6.; };
        const double scratch = .5*primitives*(primitives+1.)*mol->atoms.size()*(128.+16.*(2.*order+2.))
            + 3.*sizeof(double)*cartesian(2.*order)*cartesian(order);
        CI::checkedBytes(scratch+64.*hf.numberOfOrbitals*hf.numberOfOrbitals,budget);
        RelativityDetail::validateReference(hf,budget);
        const int k = hf.numberOfOrbitals, occ = hf.nrOccupiedLevels;
        const auto space = RelativityDetail::cisSpace(k,occ);
        const double pairs = double(occ)*(k-occ);
        if (pairs > (std::numeric_limits<int>::max)())
            throw std::length_error("CIS SOC excitation space too large");
        const int dimension = static_cast<int>(pairs);
        const int requested = options.cisRootsPerSpin ? (std::min)(dimension,options.cisRootsPerSpin) : dimension;
        // Both AO cache settings leave a completed AO table on the HF object.
        // Init uses a pair-by-pair half transform and a single packed spatial
        // block shared by the spin view, with no active-space tensor. Allow
        // extra space for the spin Fock matrix and AO/MO property matrices.
        const double tensor = CI::transformWorkspace(k,0)+128.*k*k+scratch;
        // The two parent solves run in sequence. Allow space for the larger
        // solver and recheck both limits whenever a cluster extends a window.
        double solverBytes = 0.;
        auto reserveSolver = [&](int window, CISRoots::Channel channel) {
            const bool dense = CISRoots::useDense(dimension,window,options.cisAlgorithm,false,channel);
            const double bytes = dense
                ? 80.*pairs*pairs : CI::davidsonWorkspace(dimension,window)+3.*pairs*sizeof(double);
            solverBytes = (std::max)(solverBytes,bytes);
            return dense;
        };
        auto checkWindow = [&](double n) {
            return preflight(options,n,tensor+solverBytes+(n+3.)*2.*pairs*(192.+8.*occ));
        };
        const int initial = requested+(requested<dimension);
        reserveSolver(initial,CISRoots::Channel::Singlet);
        reserveSolver(initial,CISRoots::Channel::Triplet);
        checkWindow(1.+4.*requested);
        RestrictedConfigurationIInteractionSingles cis(&hf);
        const auto excitations = cis.getSpatialExcitations();
        if (excitations.size() != std::size_t(pairs) || !cis.Init())
            throw std::runtime_error("Failed to build the CIS orbital space");
        States states{k,&hf.terminate};
        Occ reference;
        for (auto spin : {Spin::Alpha,Spin::Beta})
            for (int p = 0; p < k; ++p)
                if (p < int(hf.occupied.size()) && hf.occupied[p])
                    reference.push_back(RelativityDetail::spinSlot({spin,p},k));
        if (int(reference.size()) != 2*occ) throw std::invalid_argument("Invalid CIS occupation mask");
        states.append({{reference,1.}},{0,0,0,hf.GetTotalEnergy()});
        int parent = 1;
        std::size_t workspace = 0;
        std::array<Spectral::CISAlgorithm,2> algorithms;
        for (int spin : {0,2}) {
            // A guard root distinguishes a complete multiplet from a split
            // one. Each spin channel can require a different number of roots.
            const double other = states.components.size()+(spin ? 0. : 3.*requested);
            int take = requested;
            MatrixXd a;
            auto solve = [&]() -> CISRoots {
                for (int window=initial;;) {
                    CI::check(states.stop);
                    const auto channel = spin ? CISRoots::Channel::Triplet : CISRoots::Channel::Singlet;
                    bool dense = reserveSolver(window,channel);
                    checkWindow(other+double(take)*(spin+1));
                    // A change to dense must pass the SOC workspace check
                    // before allocating a matrix in either spin channel.
                    const Spectral::ExcitationLimits limits{window,0.,Spectral::CISAlgorithm::Davidson};
                    auto getRoots = [&]() -> CISRoots {
                        if (!dense) {
                            try {
                                return spin ? cis.tripletRoots(limits) : cis.singletRoots(limits);
                            } catch (const CI::DavidsonConvergenceError&) {
                                CI::check(states.stop);
                                if (options.cisAlgorithm != Spectral::CISAlgorithm::Automatic ||
                                    dimension >= denseCISLimit) throw;
                                dense = reserveSolver(dimension,channel);
                                checkWindow(other+double(take)*(spin+1));
                            }
                        }
                        a = spin ? cis.getSpinAdaptedCISTriplet() : cis.getSpinAdaptedCISSinglet();
                        return CISRoots(a,channel);
                    };
                    auto roots = getRoots();
                    const auto& gaps = roots.eigenvalues();
                    if (!(gaps[0] > 1.e-10))
                        throw std::runtime_error("CIS SOC requires stable, positive singlet and triplet gaps");
                    // Keep the boundary inclusive across eigensolvers, even
                    // when the user requests only exact degeneracies.
                    const double rounding = 1.e-12*(std::max)(1.,gaps[requested-1]);
                    take = completeWindow(gaps,requested,options.clusterHartree+rounding);
                    workspace = checkWindow(other+double(take)*(spin+1));
                    if (dense || take < window) return roots;
                    window += (std::min)(window,dimension-window);
                }
            };
            const auto roots = solve();
            algorithms[spin/2] = roots.algorithm;
            for (int j = 0; j < take; ++j) {
                CI::check(states.stop);
                const auto x = roots.eigenvectors().col(j);
                const double gap = roots.eigenvalues()[j];
                // Davidson already recomputes each physical residual at
                // 1e-11 Ha using the matrix-free action.
                if (a.size() && !((a*x-gap*x).norm() <= 1.e-9*(1.+gap)))
                    throw std::runtime_error("CIS parent residual too large");
                Expansion root;
                for (int i = 0; i < int(excitations.size()); ++i) {
                    const auto [hole,particle] = excitations[i];
                    for (int offset : {0,k}) {
                        auto d = reference;
                        const int remove = CI::act(d,hole+offset,false);
                        const int create = CI::act(d,particle+offset,true);
                        root[d] += remove*create*(spin && offset ? -1. : 1.)*x[i]/std::sqrt(2.);
                    }
                }
                states.multiplet(root,{parent++,spin,0,hf.GetTotalEnergy()+gap});
            }
        }
        auto result = contract(hf,hf.C,space,states,options,workspace);
        result.singletAlgorithm = algorithms[0];
        result.tripletAlgorithm = algorithms[1];
        return result;
    }
}
