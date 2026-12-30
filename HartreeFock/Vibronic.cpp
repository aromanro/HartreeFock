#include "Vibrations.h"
#include "EnergySurface.h"
#include "RadialDVR.h"
#include "VibrationalSolverPolicy.h"
#include <Eigen/Eigenvalues>
#include <Eigen/QR>
#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace HartreeFock {
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    namespace {
        void checkCancel(const std::atomic_bool* cancel)
        {
            if (cancel && *cancel) throw std::runtime_error("Vibronic calculation cancelled.");
        }

        double spacing(const VectorXd& r)
        {
            if (r.size() < 5 || !r.allFinite() || !(r[0] > 0.))
                throw std::invalid_argument("Provide positive radial distances in bohr.");
            const double h = (r[r.size()-1] - r[0]) / (r.size()-1);
            if (!(h > 0.) || ((r.tail(r.size()-1) - r.head(r.size()-1)).array() - h).abs().maxCoeff() > 1.e-8*h)
                throw std::invalid_argument("The radial grid must be increasing and uniform with no missing points.");
            return h;
        }

        double checkPair(const RadialLevels& lower, const RadialLevels& upper)
        {
            const double h = spacing(lower.radiiBohr);
            for (const auto* p : {&lower,&upper}) {
                if (!p->energiesHartree.size() || p->wavefunctions.rows() != p->radiiBohr.size() ||
                    p->wavefunctions.cols() != p->energiesHartree.size() || !p->wavefunctions.allFinite() ||
                    !p->energiesHartree.allFinite() || !(p->reducedMass > 0.) || !std::isfinite(p->reducedMass) ||
                    (h*p->wavefunctions.colwise().squaredNorm().array() - 1.).abs().maxCoeff() > 1.e-9)
                    throw std::invalid_argument("Invalid radial eigensystem.");
            }
            if (lower.reducedMass != upper.reducedMass || lower.radiiBohr.size() != upper.radiiBohr.size() ||
                !lower.radiiBohr.isApprox(upper.radiiBohr,1.e-12))
                throw std::invalid_argument("Use the same reduced mass and radial grid on both surfaces.");
            return h;
        }

        // Same length-gauge prefactor as ElectronicTransition::getEinsteinA.
        double emissionWeight(double energy, double strength, bool power)
        {
            const double rate = 3.213001165e10 * (2./3.) * energy * energy * energy * strength;
            return power ? rate * energy : rate;
        }

        double absorptionWeight(double energy, double strength)
        {
            return (2./3.) * energy * strength;
        }

        MatrixXd radialStrengths(const RadialLevels& lower, const RadialLevels& upper,
            const MatrixXd& dipole, bool coldAbsorption)
        {
            const double h = checkPair(lower,upper);
            if (lower.J || upper.J || (dipole.rows() != 1 && dipole.rows() != lower.radiiBohr.size()) ||
                (dipole.cols() != 1 && dipole.cols() != 3) || !dipole.allFinite())
                throw std::invalid_argument("Band origins require J=0 and a constant or grid-aligned transition moment.");
            const auto v = lower.wavefunctions.leftCols(coldAbsorption ? 1 : lower.wavefunctions.cols());
            if (dipole.rows() == 1) {
                const MatrixXd overlap = h * v.transpose() * upper.wavefunctions;
                return dipole.squaredNorm() * overlap.array().square().matrix();
            }
            MatrixXd strengths = MatrixXd::Zero(v.cols(),upper.wavefunctions.cols());
            for (int k = 0; k < dipole.cols(); ++k) {
                const MatrixXd moment = h * v.transpose() * dipole.col(k).asDiagonal() * upper.wavefunctions;
                strengths.array() += moment.array().square();
            }
            return strengths;
        }
    }

    DiatomicCurve ScanDiatomic(const SurfaceSpec& s, const VectorXd& r,
        const std::atomic_bool* cancel, const VectorXd& massesU)
    {
        checkCancel(cancel);
        spacing(r);
        if (r.size()>maxRadialGridPoints) throw std::length_error("At most 16386 radial grid points.");
        if (s.molecule.atoms.size() != 2) throw std::invalid_argument("Radial scans require two nuclei.");
        const auto mass = massesU.size() ? massesU : IsotopeMasses(s.molecule);
        if (mass.size() != 2 || !(mass.minCoeff() > 0.) || !std::isfinite(mass.sum()))
            throw std::invalid_argument("Specify two positive isotope masses.");
        const bool excited = s.method == PostHFMethod::CIS || s.quantity == CIScanQuantity::ExcitedTotal;
        DiatomicCurve curve;
        const auto n = r.size();
        curve.radiiBohr = r;
        curve.lowerHartree.resize(n);
        curve.stateOverlap.resize(n);
        curve.reducedMass = ElectronMassesPerU * (mass[0]/mass.sum()) * mass[1];
        if (excited) {
            curve.upperHartree.resize(n);
            curve.transitionDipole.resize(n,3);
            curve.matchedRoots.resize(n);
            curve.lowerSpinSquared.resize(n);
            curve.upperSpinSquared.resize(n);
            curve.approximateDipole = s.scalarCorrection || (s.method && CorrectCAS(*s.method,s.ci));
        } else curve.permanentDipole.resize(n);
        // Holding the centre of mass fixed also gives meaningful permanent
        // dipole differences on charged molecules. Do not realign the axis.
        VectorXd x = CoordinatesBohr(s.molecule);
        const Eigen::Vector3d bond = x.tail<3>() - x.head<3>();
        if (!(bond.norm() > 0.) || !x.allFinite()) throw std::invalid_argument("Invalid initial bond direction.");
        const Eigen::Vector3d axis = bond.normalized();
        const Eigen::Vector3d center = (mass[0]*x.head<3>() + mass[1]*x.tail<3>()) / mass.sum();
        const double charge = double(s.molecule.atoms[0].Z)+s.molecule.atoms[1].Z
            -s.molecule.ElectronsNumber();
        auto coordinates=[&](Eigen::Index i) {
            VectorXd position(6);
            position.head<3>() = center - axis*(r[i]*mass[1]/mass.sum());
            position.tail<3>() = center + axis*(r[i]*mass[0]/mass.sum());
            return position;
        };
        auto record=[&](Eigen::Index i,const SurfacePoint& p) {
            curve.field.include(p.field);
            curve.stateOverlap[i] = p.stateOverlap;
            if (excited) {
                if (!(p.gapHartree > 0.)) throw std::runtime_error("Missing positive tracked excitation.");
                curve.upperHartree[i] = p.totalHartree;
                curve.lowerHartree[i] = p.totalHartree - p.gapHartree;
                curve.transitionDipole.row(i) = p.transitionDipole.transpose();
                curve.matchedRoots[i] = p.root;
                if (p.cisAlgorithm!=Spectral::CISAlgorithm::Automatic)
                    curve.cisAlgorithms.push_back(p.cisAlgorithm);
                curve.lowerSpinSquared[i] = p.lowerSpinSquared;
                curve.upperSpinSquared[i] = p.upperSpinSquared;
            } else {
                if (p.dipoleSource == DipoleSource::Unavailable)
                    throw std::invalid_argument("No permanent dipole for this energy method. Select a supported property method.");
                curve.lowerHartree[i] = p.totalHartree;
                // Express ionic moments about the center of mass. Different
                // rotational branches need not have orthogonal radial states.
                curve.permanentDipole[i] = axis.dot(p.dipole-charge*center);
                curve.approximateDipole = p.dipoleSource == DipoleSource::ReferenceHF ||
                    p.dipoleSource == DipoleSource::ParentCI;
            }
        };
        // A tracked CI root, transported active space or seeded SCF needs
        // the preceding solution. An unseeded ground-state solve only uses
        // it to verify the occupied-space overlap, which can be done later.
        const bool tracked=excited || s.seedFromAnchor || (s.method && IsCI(*s.method));
        const int workers=tracked ? 1 : SurfaceJobCount(s.jobs,n,SurfaceJobBytes(s));
        auto spec=s;
        spec.progress={};
        if (workers>1) spec.jobs=1; // no nested field-probe pool
        const char* stage=tracked ? "Tracking diatomic states" : "Diatomic geometries";
        if (s.progress) s.progress(stage,0,n);
        SurfacePoint prior;
        // Bounded batches avoid retaining a whole curve of SCF wavefunctions.
        const Eigen::Index batch=workers>1 ? 2*workers : 1;
        for (Eigen::Index start=0;start<n;start+=batch) {
            const auto count=(std::min)(n-start,batch);
            std::vector<SurfacePoint> samples(count);
            RunSurfaceJobs(workers,count,0.,stage,{},cancel,
                [&](std::size_t k,const std::atomic_bool* stop) {
                    samples[k]=EvaluateSurface(spec,coordinates(start+k),
                        workers==1 && start ? &prior : nullptr,stop);
                });
            for (Eigen::Index k=0;k<count;++k) {
                checkCancel(cancel);
                auto& point=samples[k];
                if (workers>1 && start+k) {
                    point.stateOverlap=OccupiedSurfaceOverlap(prior,point,cancel);
                    if (!(point.stateOverlap>=s.minimumOverlap))
                        throw std::runtime_error("Lost occupied HF subspace.");
                }
                record(start+k,point);
                prior=std::move(point);
                if (s.progress) s.progress(stage,start+k+1,n);
            }
        }
        checkCancel(cancel);
        return curve;
    }

    // Optional cutoff probes can be outside the usable box. Only require
    // resolution and convergence for the levels needed by the actual band.
    static RadialLevels solveRadial(const VectorXd& r, const VectorXd& potential, double mass,
        int count, int J, const std::atomic_bool* cancel, double maxEdgeProbability, bool probe,
        Spectral::CISAlgorithm algorithm, const RadialLevels* previous=nullptr)
    {
        using Spectral::CISAlgorithm;
        checkCancel(cancel);
        const double h=spacing(r);
        const auto n=r.size()-2;
        if (r.size()>maxRadialGridPoints) throw std::length_error("At most 16386 radial grid points.");
        if (potential.size()!=r.size() || !potential.allFinite() || !(mass>0.) || !std::isfinite(mass) ||
            J<0 || count<1 || count>n || !(maxEdgeProbability>0. && maxEdgeProbability<=1.) ||
            (algorithm!=CISAlgorithm::Automatic && algorithm!=CISAlgorithm::Dense && algorithm!=CISAlgorithm::Davidson))
            throw std::invalid_argument("Invalid radial potential, mass, quantum numbers, solver or edge tolerance.");
        int candidates=probe ? (std::min)(count+2,int(n)) : count;
        const bool iterative=selectRadialAlgorithm(int(n),count,algorithm,probe)==CISAlgorithm::Davidson;
        if (!iterative && n>maxDenseRadialPoints)
            throw std::length_error("Dense radial DVR is limited to 2048 interior points. Request fewer levels with Automatic or Davidson-Liu.");
        if (count>maxRadialLevels)
            throw std::length_error("Request at most 2048 radial levels.");
        const VectorXd effective=potential.array()+J*(J+1.)/(2.*mass*r.array().square());
        const double base=effective.minCoeff();
        const VectorXd shifted=effective.segment(1,n).array()-base;
        const double length=h*(n+1.);
        const double pi=std::acos(-1.);
        VectorXd kinetic(n);
        for (Eigen::Index k=0;k<n;++k) {
            const double p=pi*(k+1.)/length;
            kinetic[k]=p*p/(2.*mass);
        }
        if (!effective.allFinite() || !shifted.allFinite() || !kinetic.allFinite() || !(kinetic[0]>0.))
            throw std::runtime_error("Non-finite radial Hamiltonian.");
        CI::Eigenstates eig;
        VectorXd tail;
        if (iterative) {
            MatrixXd guesses;
            if (previous)
                guesses=previous->wavefunctions.block(1,0,n,(std::min)(int(previous->wavefunctions.cols()),candidates))*std::sqrt(h);
            auto solve=[&] {
                eig=DVR::davidson(shifted,kinetic,h,mass,candidates,tail,cancel,guesses);
            };
            if (candidates==count || !DVR::tryProbe(n,algorithm,cancel,solve)) {
                candidates=count;
                solve();
            }
        } else {
            MatrixXd sine(n,n);
            for (Eigen::Index k=0;k<n;++k) {
                checkCancel(cancel);
                for (Eigen::Index i=0;i<n;++i)
                    sine(i,k)=std::sqrt(2./(n+1.))*std::sin(pi*(k+1.)*(i+1.)/(n+1.));
            }
            MatrixXd H=sine*kinetic.asDiagonal()*sine.transpose();
            H.diagonal()+=shifted;
            if (!H.allFinite()) throw std::runtime_error("Non-finite radial Hamiltonian.");
            checkCancel(cancel);
            Eigen::SelfAdjointEigenSolver<MatrixXd> dense(H);
            checkCancel(cancel);
            if (dense.info()!=Eigen::Success || !dense.eigenvalues().allFinite())
                throw std::runtime_error("Radial Hamiltonian diagonalization failed.");
            const bool reflect=DVR::symmetric(shifted);
            const int solved=candidates+(reflect && candidates<n);
            eig.energies=dense.eigenvalues().head(solved);
            eig.vectors=dense.eigenvectors().leftCols(solved);
            if (reflect) DVR::resolveParity(eig,kinetic[n-1]);
            tail=(sine.rightCols((n+9)/10).transpose()*eig.vectors.leftCols(candidates)).colwise().squaredNorm().transpose();
        }
        const double wall=(std::min)(effective[0],effective[r.size()-1]);
        const Eigen::Index edge=(std::max)(Eigen::Index(1), Eigen::Index(std::ceil(.03*(n+1.))));
        const VectorXd edges=(eig.vectors.topRows(edge).colwise().squaredNorm() +
            eig.vectors.bottomRows(edge).colwise().squaredNorm()).transpose();
        if (eig.energies[count-1]+base>=wall || edges.head(count).maxCoeff()>maxEdgeProbability)
            throw DVR::ResolutionError("Radial domain does not contain both turning points and tails. Extend it or request fewer levels.");
        // Localization at the center alone can also mean the grid is much
        // too coarse. Check the upper tenth of the sine-basis kinetic spectrum.
        if (tail.head(count).maxCoeff()>1.e-5)
            throw DVR::ResolutionError("Radial grid does not resolve the wavefunctions. Increase the point count at fixed endpoints.");
        while (candidates>count && eig.energies[count]+base<wall &&
            edges[count]<=maxEdgeProbability && tail[count]<=1.e-5) ++count;
        RadialLevels levels;
        levels.algorithm=iterative ? CISAlgorithm::Davidson : CISAlgorithm::Dense;
        levels.products=eig.products;
        levels.restarts=eig.restarts;
        levels.radiiBohr=r;
        levels.J=J;
        levels.reducedMass=mass;
        levels.energiesHartree=eig.energies.head(count).array()+base;
        levels.wavefunctions=MatrixXd::Zero(r.size(),count);
        levels.wavefunctions.middleRows(1,n)=eig.vectors.leftCols(count)/std::sqrt(h);
        levels.edgeProbability=edges.head(count);
        return levels;
    }

    RadialLevels SolveRadial(const VectorXd& r, const VectorXd& potential, double mass,
        int count, int J, const std::atomic_bool* cancel, double maxEdgeProbability, Spectral::CISAlgorithm algorithm)
    {
        return DVR::withRecovery(r.size()-2,algorithm,cancel,[&](Spectral::CISAlgorithm solver) {
            return solveRadial(r,potential,mass,count,J,cancel,maxEdgeProbability,false,solver);
        });
    }

    MatrixXd RadialOverlaps(const RadialLevels& lower, const RadialLevels& upper)
    {
        const double h = checkPair(lower,upper);
        return h * lower.wavefunctions.transpose() * upper.wavefunctions;
    }

    double RadialFitLevel::termCm(int J) const
    {
        if (J < 0 || !(bCm > 0.) || !std::isfinite(dCm) || !std::isfinite(bCm) || !std::isfinite(originCm))
            throw std::invalid_argument("Invalid rotational quantum number or fitted constants.");
        const double x = J*(J+1.);
        const double term = originCm + x*(bCm-dCm*x);
        if (!std::isfinite(term)) throw std::runtime_error("Nonfinite fitted rotational term.");
        return term;
    }

    double RadialFit::transitionCm(int lowerV, int upperV, int lowerJ, int upperJ) const
    {
        if (lowerV < 0 || upperV <= lowerV || size_t(upperV) >= levels.size() ||
            lowerJ < 0 || upperJ < 0 || lowerJ > maxJ || upperJ > maxJ || std::abs(upperJ-lowerJ) != 1)
            throw std::invalid_argument("Use a P or R absorption line within the fitted v and J range.");
        return levels[upperV].termCm(upperJ) - levels[lowerV].termCm(lowerJ);
    }

    namespace {
        MatrixXd fitTable(int levels, int maxJ)
        {
            // J=0 fixes the origin. Two distinct nonzero J values are needed
            // to separate B from D. The final R line can use J=10000+1.
            if (maxJ < 2 || maxJ > 10001 || levels < 1 || levels > maxRadialLevels)
                throw std::invalid_argument("Fit at least one vibrational level through J=2 or higher (maximum 10001).");
            return MatrixXd(maxJ+1,levels);
        }

        RadialFit fitTerms(const MatrixXd& energies, const std::atomic_bool* cancel)
        {
            checkCancel(cancel);
            RadialFit fit;
            fit.maxJ = int(energies.rows()-1);
            const double scale = fit.maxJ*(fit.maxJ+1.);
            MatrixXd design(fit.maxJ,2);
            for (int j = 1; j <= fit.maxJ; ++j) {
                const double x = j*(j+1.)/scale;
                design.row(j-1) << x,-x*x;
            }
            // Use one scaled QR for every v. Subtract the exact J=0 term
            // before converting to inverse centimetres to remove the large
            // common electronic energy without fitting a floating intercept.
            const Eigen::ColPivHouseholderQR<MatrixXd> qr(design);
            if (qr.rank() != 2) throw std::runtime_error("Singular rotational fit.");
            for (int v = 0; v < energies.cols(); ++v) {
                checkCancel(cancel);
                const VectorXd shifts = (energies.col(v).tail(fit.maxJ).array() - energies(0,v)) *
                    Spectral::wavenumberPerHartree;
                const Eigen::Vector2d coefficients = qr.solve(shifts);
                const VectorXd error = design * coefficients - shifts;
                RadialFitLevel level;
                level.originCm = (energies(0,v)-energies(0,0))*Spectral::wavenumberPerHartree;
                level.bCm = coefficients[0]/scale;
                level.dCm = coefficients[1]/(scale*scale);
                level.rmsCm = error.norm()/std::sqrt(fit.maxJ+1.); // zero residual at J=0
                level.maxErrorCm = error.cwiseAbs().maxCoeff();
                if (!std::isfinite(level.originCm) || !coefficients.allFinite() || !std::isfinite(level.rmsCm) ||
                    !(level.bCm > 0.) || level.bCm <= 2.*level.dCm*fit.maxJ*fit.maxJ)
                    throw std::runtime_error("Invalid or decreasing fitted rotational terms. Reduce the J range.");
                fit.levels.push_back(level);
            }
            return fit;
        }
    }

    RadialFit FitRadialConstants(const DiatomicCurve& curve, double mass, int levels, int maxJ,
        const std::atomic_bool* cancel, Spectral::CISAlgorithm algorithm)
    {
        return DVR::withRecovery(curve.radiiBohr.size()-2,algorithm,cancel,[&](Spectral::CISAlgorithm solver) {
            checkCancel(cancel);
            auto energies = fitTable(levels,maxJ);
            RadialLevels shell;
            for (int j = 0; j <= maxJ; ++j) {
                shell = solveRadial(curve.radiiBohr,curve.lowerHartree,mass,levels,j,cancel,1.e-6,false,
                    solver,j ? &shell : nullptr);
                energies.row(j) = shell.energiesHartree.transpose();
            }
            auto fit = fitTerms(energies,cancel);
            fit.algorithm = shell.algorithm;
            return fit;
        });
    }

    static std::vector<RadialTransition> radialBand(const DiatomicCurve& curve, double mass,
        int levels, int populatedLevels, int maxLowerJ, double temperatureK, const std::atomic_bool* cancel,
        double evenSpinWeight, double oddSpinWeight, RadialDiagnostics* diagnostics, RadialFit* fit,
        Spectral::CISAlgorithm algorithm)
    {
        checkCancel(cancel);
        const double h = spacing(curve.radiiBohr);
        if (curve.permanentDipole.size() != curve.radiiBohr.size() || !curve.permanentDipole.allFinite() ||
            populatedLevels < 1 || populatedLevels >= levels || maxLowerJ < 0 || maxLowerJ > 10000 ||
            !(temperatureK >= 0. && std::isfinite(temperatureK)))
            throw std::invalid_argument("Invalid signed permanent dipoles or lower rovibrational population settings.");
        if (!std::isfinite(evenSpinWeight) || !std::isfinite(oddSpinWeight) ||
            evenSpinWeight < 0. || oddSpinWeight < 0. || (evenSpinWeight == 0. && oddSpinWeight == 0.))
            throw std::invalid_argument("Provide nonnegative finite even and odd J spin weights with at least one positive.");
        const auto spin = [&](int j) { return j%2 ? oddSpinWeight : evenSpinWeight; };
        const int firstJ = evenSpinWeight == 0. ? 1 : 0;
        if (maxLowerJ < firstJ)
            throw std::invalid_argument("An odd-only species requires maximum lower J of at least one.");
        const double kT = temperatureK * BoltzmannHartreePerK;
        const int lastJ = kT == 0. ? firstJ : maxLowerJ - int(spin(maxLowerJ) == 0.);
        RadialDiagnostics stats;
        if (diagnostics) stats.secondLevelWeight=0.;
        std::vector<RadialTransition> lines;
        MatrixXd energies;
        if (fit) energies = fitTable(levels,maxLowerJ+1);
        // Stream adjacent J pairs. The transpose supplies the P branch for
        // J+1 -> J and avoids retaining or recomputing previous eigensystems.
        const auto record = [&](const RadialLevels& state) {
            stats.products += state.products;
            stats.restarts += state.restarts;
            stats.algorithm = state.algorithm;
        };
        const auto shell = [&](int j,const RadialLevels* previous) {
            auto state = solveRadial(curve.radiiBohr,curve.lowerHartree,mass,levels,j,cancel,1.e-6,
                diagnostics != nullptr,algorithm,previous);
            record(state);
            if (fit) energies.row(j) = state.energiesHartree.head(levels).transpose();
            return state;
        };
        auto current = shell(0,nullptr), next = shell(1,&current);
        // Shift by the lowest allowed energy before dividing by kT. Remove
        // a common log weight so extremely large/small spin weights are safe.
        const double e0 = firstJ ? next.energiesHartree[0] : current.energiesHartree[0];
        double reference = std::log(spin(firstJ));
        if (kT > 0. && !firstJ && lastJ >= 1 && oddSpinWeight > 0.)
            reference = (std::max)(reference,std::log(oddSpinWeight)-(next.energiesHartree[0]-e0)/kT);
        const auto population = [&](const RadialLevels& state, int v) {
            if (kT == 0.) return v == 0 && state.J == firstJ ? 1. : 0.;
            const double weight = spin(state.J);
            if (weight == 0.) return 0.;
            return (2.*state.J+1.) * std::exp(std::log(weight)-reference-(state.energiesHartree[v]-e0)/kT);
        };
        // Adding centrifugal energy can only raise the lowest eigenvalue.
        // Once even the larger spin weight and maximum magnetic degeneracy
        // give zero population, no later lower shell can contribute. A fit
        // still needs all requested terms, independently of temperature.
        const double maxLogWeight = std::log((std::max)(evenSpinWeight,oddSpinWeight))-reference+
            std::log(2.*(maxLowerJ+2)+1.);
        const auto exhausted = [&](const RadialLevels& state) {
            if (kT==0. || state.J<=firstJ) return false;
            const double bound = maxLogWeight-(state.energiesHartree[0]-e0)/kT;
            return bound<0. && std::exp(bound)==0.;
        };
        double partition = 0.;
        for (int j = 0; j <= lastJ; ++j) {
            if (exhausted(current)) break;
            if (j) next = shell(j+1,&current);
            const MatrixXd moment = h * current.wavefunctions.transpose() *
                curve.permanentDipole.asDiagonal() * next.wavefunctions;
            if (diagnostics) stats.nextVRatio += population(current,populatedLevels);
            for (int v = 0; v < populatedLevels; ++v) {
                checkCancel(cancel);
                const double r = population(current,v), p = j < lastJ ? population(next,v) : 0.;
                partition += r;
                for (int w = v+1; w < levels + (diagnostics ? 2 : 0); ++w) {
                    const auto append = [&](const RadialLevels& a, const RadialLevels& b, double prob) {
                        if (prob == 0.) return;
                        if (w >= b.energiesHartree.size()) {
                            if (w==levels) stats.levelCheckComplete=false;
                            stats.secondLevelWeight.reset();
                            return;
                        }
                        const double e = b.energiesHartree[w] - a.energiesHartree[v];
                        if (e <= 0.) return;
                        const double mu = a.J < b.J ? moment(v,w) : moment(w,v);
                        const double strength = mu*mu * (j+1.) / (2.*a.J+1.);
                        const double net = kT > 0. ? -std::expm1(-e/kT) : 1.;
                        const double weight = 2.*e*strength*prob*net;
                        if (w > levels) {
                            if (stats.secondLevelWeight) *stats.secondLevelWeight += weight;
                        } else if (w == levels) stats.nextLevelWeight += weight;
                        else lines.push_back({v,w,a.J,b.J,e,strength,weight});
                    };
                    append(current,next,r);
                    append(next,current,p);
                }
            }
            current = std::move(next);
        }
        if (!(partition > 0. && std::isfinite(partition))) throw std::runtime_error("Invalid radial partition sum.");
        for (auto& line : lines) {
            line.weight /= partition;
            stats.includedWeight += line.weight;
        }
        // Zero temperature and spin exclusions can skip high shells in
        // the population sum. Fit a fixed range independent of populations.
        if (fit) for (int j = current.J+1; j <= maxLowerJ+1; ++j) current = shell(j,&current);
        if (diagnostics) {
            // Probe both parities. The R branch already supplies Jmax+1
            // unless the last requested lower shell has zero spin weight.
            // At most one extra solve is needed, with no upper states.
            for (int j = maxLowerJ+1; kT > 0. && j <= maxLowerJ+2; ++j) {
                if (exhausted(current)) break;
                if (spin(j) == 0.) continue;
                if (current.J != j) {
                    const bool available = DVR::tryProbe(curve.radiiBohr.size()-2,algorithm,cancel,[&] {
                        current = solveRadial(curve.radiiBohr,curve.lowerHartree,mass,populatedLevels,j,cancel,
                            1.e-6,false,stats.algorithm,&current);
                    });
                    if (!available) {
                        stats.jCheckComplete = false;
                        continue;
                    }
                    record(current);
                }
                for (int v = 0; v < populatedLevels; ++v)
                    stats.nextJRatio += population(current,v);
            }
            stats.nextVRatio /= partition;
            stats.nextJRatio /= partition;
            stats.nextLevelWeight /= partition;
            if (stats.secondLevelWeight) *stats.secondLevelWeight /= partition;
            checkCancel(cancel);
        }
        if (fit) {
            *fit = fitTerms(energies,cancel);
            fit->algorithm = stats.algorithm;
        }
        if (diagnostics) *diagnostics = stats;
        return lines;
    }

    std::vector<RadialTransition> RadialInfrared(const DiatomicCurve& curve, double mass,
        int levels, int populatedLevels, int maxLowerJ, double temperatureK, const std::atomic_bool* cancel,
        double evenSpinWeight, double oddSpinWeight, RadialDiagnostics* diagnostics, RadialFit* fit,
        Spectral::CISAlgorithm algorithm)
    {
        return DVR::withRecovery(curve.radiiBohr.size()-2,algorithm,cancel,[&](Spectral::CISAlgorithm solver) {
            return radialBand(curve,mass,levels,populatedLevels,maxLowerJ,temperatureK,cancel,
                evenSpinWeight,oddSpinWeight,diagnostics,fit,solver);
        });
    }

    std::vector<RadialTransition> VibronicEmission(const RadialLevels& lower, const RadialLevels& upper,
        const MatrixXd& dipole, const VectorXd& upperPopulations, bool radiantPower)
    {
        const auto strengths = radialStrengths(lower,upper,dipole,false);
        const auto nl = lower.energiesHartree.size(), nu = upper.energiesHartree.size();
        VectorXd population = upperPopulations;
        if (!population.size()) population = VectorXd::Unit(nu,0);
        if (population.size() != nu || !population.allFinite() || population.minCoeff() < 0. ||
            !std::isfinite(population.sum()) || !(population.sum() > 0.))
            throw std::invalid_argument("Invalid upper vibrational populations.");
        population /= population.sum();
        std::vector<RadialTransition> lines;
        for (int j = 0; j < nu; ++j)
            for (int i = 0; i < nl; ++i) {
                const double e = upper.energiesHartree[j] - lower.energiesHartree[i];
                if (e > 0.) lines.push_back({i,j,0,0,e,strengths(i,j),
                    emissionWeight(e,strengths(i,j)*population[j],radiantPower)});
            }
        return lines;
    }

    std::vector<RadialTransition> VibronicAbsorption(const RadialLevels& lower, const RadialLevels& upper,
        const MatrixXd& dipole)
    {
        const auto strengths = radialStrengths(lower,upper,dipole,true);
        std::vector<RadialTransition> lines;
        for (int j = 0; j < strengths.cols(); ++j) {
            const double e = upper.energiesHartree[j] - lower.energiesHartree[0];
            if (e > 0.) lines.push_back({0,j,0,0,e,strengths(0,j),absorptionWeight(e,strengths(0,j))});
        }
        return lines;
    }

    RelaxationEnergies EmissionGaps(double e00, double e10, double e01, double e11,
        std::optional<double> groundZPE, std::optional<double> excitedZPE)
    {
        RelaxationEnergies gaps{e10-e00,e11-e01,e11-e00,(e10-e00)-(e11-e01),{}};
        if (!(gaps.absorption > 0. && gaps.emission > 0. && gaps.adiabatic > 0.) ||
            !std::isfinite(gaps.adiabatic) || !std::isfinite(gaps.relaxation))
            throw std::invalid_argument("Check the energy ordering and common energy reference at both minima.");
        if (groundZPE.has_value() != excitedZPE.has_value())
            throw std::invalid_argument("The 0-0 energy requires both zero-point energies.");
        if (groundZPE) {
            if (!(*groundZPE >= 0. && *excitedZPE >= 0.) || !std::isfinite(*groundZPE + *excitedZPE))
                throw std::invalid_argument("Expected nonnegative zero-point energies.");
            gaps.zeroZero = gaps.adiabatic + (*excitedZPE - *groundZPE);
        }
        return gaps;
    }

    DisplacementModel DisplacedOscillators(const NormalModes& m, const VectorXd& gradient, int maxQuanta)
    {
        const auto n = m.frequenciesCm.size();
        if (!n || m.imaginary || m.marginal || m.frequenciesCm.minCoeff() <= 0. ||
            !m.frequenciesCm.allFinite() || m.cartesianModes.cols() != n ||
            gradient.size() != m.cartesianModes.rows() || !gradient.allFinite() || maxQuanta < 0 || maxQuanta > 10000)
            throw std::invalid_argument("IMDHO requires real positive modes and an excited-state gradient at the same geometry.");
        DisplacementModel model;
        model.frequenciesHartree = m.frequenciesCm / Spectral::wavenumberPerHartree;
        const auto omega = model.frequenciesHartree.array();
        model.shifts = -(m.cartesianModes.transpose() * gradient).array() / omega.square();
        model.huangRhys = .5 * omega * model.shifts.array().square();
        if (!model.huangRhys.allFinite()) throw std::runtime_error("Invalid harmonic displacements.");
        model.poisson.resize(maxQuanta+1,n);
        for (int k = 0; k < n; ++k) {
            const double s = model.huangRhys[k];
            model.poisson(0,k) = std::exp(-s);
            // Log weights remain usable even when the 0-0 factor underflows.
            for (int v = 1; v <= maxQuanta; ++v)
                model.poisson(v,k) = s == 0. ? 0. : std::exp(-s + v*std::log(s) - std::lgamma(v+1.));
        }
        model.retainedProbability = model.poisson.colwise().sum().prod();
        return model;
    }

    static std::vector<Spectral::WeightedLine> harmonicBand(const DisplacementModel& m, double zeroZeroHartree,
        double dipoleStrength, bool absorption, bool radiantPower, double minProbability, const std::atomic_bool* cancel)
    {
        checkCancel(cancel);
        if (!(zeroZeroHartree > 0. && dipoleStrength >= 0. && std::isfinite(zeroZeroHartree + dipoleStrength) &&
            minProbability >= 0. && minProbability < 1.) || !m.poisson.size() ||
            m.poisson.cols() != m.frequenciesHartree.size() || !m.poisson.allFinite() ||
            !m.frequenciesHartree.allFinite() || m.frequenciesHartree.minCoeff() <= 0. ||
            m.poisson.minCoeff() < 0. || m.poisson.maxCoeff() > 1.)
            throw std::invalid_argument("Invalid harmonic model or emission limits.");
        // The parallel equal-frequency model has identical FC weights in
        // both directions. Each extra quantum raises absorption energy or
        // lowers emission energy. Conditional probabilities are at most one.
        std::vector<Spectral::WeightedLine> lines{{zeroZeroHartree,1.}}, next;
        for (int k = 0; k < m.poisson.cols(); ++k) {
            next.clear();
            for (const auto& line : lines) {
                checkCancel(cancel);
                for (int v = 0; v < m.poisson.rows(); ++v) {
                    const double e = line.energyHartree + (absorption ? v : -v)*m.frequenciesHartree[k];
                    if (e <= 0.) break;
                    const double probability = line.weight * m.poisson(v,k);
                    if (probability <= minProbability) continue;
                    if (next.size() >= 1000000)
                        throw std::length_error("Too many vibronic combinations. Raise the probability cutoff.");
                    next.push_back({e,probability});
                }
            }
            lines.swap(next);
        }
        for (auto& line : lines)
            line.weight = absorption ? absorptionWeight(line.energyHartree,line.weight*dipoleStrength)
                : emissionWeight(line.energyHartree,line.weight*dipoleStrength,radiantPower);
        return lines;
    }

    std::vector<Spectral::WeightedLine> HarmonicEmission(const DisplacementModel& m, double zeroZeroHartree,
        double dipoleStrength, bool radiantPower, double minProbability, const std::atomic_bool* cancel)
    {
        return harmonicBand(m,zeroZeroHartree,dipoleStrength,false,radiantPower,minProbability,cancel);
    }

    std::vector<Spectral::WeightedLine> HarmonicAbsorption(const DisplacementModel& m, double zeroZeroHartree,
        double dipoleStrength, double minProbability, const std::atomic_bool* cancel)
    {
        return harmonicBand(m,zeroZeroHartree,dipoleStrength,true,false,minProbability,cancel);
    }

    DuschinskyTransform AlignVibrations(const Systems::Molecule& groundGeometry, const NormalModes& g,
        const Systems::Molecule& excitedGeometry, const NormalModes& e)
    {
        const Eigen::Index n = groundGeometry.atoms.size(), count = g.frequenciesCm.size();
        if (n < 2 || !count || groundGeometry.atoms.size() != excitedGeometry.atoms.size() ||
            g.massesU.size() != n || e.massesU.size() != n || !g.massesU.isApprox(e.massesU,1.e-12))
            throw std::invalid_argument("Vibronic spectra require matching atoms and isotopes.");
        for (const auto* m : { &g,&e }) {
            if (m->modes.rows() != 3*n || m->modes.cols() != count || m->frequenciesCm.size() != count ||
                m->imaginary || m->marginal || m->borderlineLinear || m->frequenciesCm.minCoeff() <= 0. ||
                !m->modes.allFinite() || !m->frequenciesCm.allFinite() || m->massesU.minCoeff() <= 0. ||
                !m->massesU.allFinite() || !(m->modes.transpose()*m->modes).isIdentity(1.e-8))
                throw std::invalid_argument("Align two complete orthonormal sets of real positive modes.");
        }
        for (Eigen::Index i = 0; i < n; ++i)
            if (groundGeometry.atoms[i].Z != excitedGeometry.atoms[i].Z)
                throw std::invalid_argument("Keep a common atom order for vibronic spectra.");

        const VectorXd xg = CoordinatesBohr(groundGeometry), xe = CoordinatesBohr(excitedGeometry);
        const Eigen::Map<const MatrixXd> rg(xg.data(),3,n), re(xe.data(),3,n);
        const auto mass = ElectronMassesPerU * g.massesU;
        const Eigen::Vector3d cg = rg * mass / mass.sum(), ce = re * mass / mass.sum();
        if (!cg.allFinite() || !ce.allFinite()) throw std::invalid_argument("Invalid molecular frame.");
        const MatrixXd G = rg.colwise() - cg, E = re.colwise() - ce;
        // A rigid fit is meaningful only if the supplied modes are expressed
        // in the coordinates of their own geometry. A rotated geometry paired
        // with stale eigenvectors can otherwise produce plausible false bands.
        const auto checkFrame = [&](const MatrixXd& positions, const NormalModes& m) {
            if (m.rigidRank + count != 3*n || (m.rigidRank != 5 && m.rigidRank != 6))
                throw std::invalid_argument("Incomplete vibrational mode set.");
            MatrixXd translations = MatrixXd::Zero(3,count), rotations = MatrixXd::Zero(3,count);
            double radius2 = 0.;
            for (Eigen::Index i = 0; i < n; ++i) {
                const Eigen::Vector3d r = positions.col(i);
                const double root = std::sqrt(mass[i]);
                translations += root*m.modes.middleRows(3*i,3);
                radius2 += mass[i]*r.squaredNorm();
                for (Eigen::Index k = 0; k < count; ++k)
                    rotations.col(k) += root*r.cross(m.modes.block<3,1>(3*i,k));
            }
            if (m.rigidRank==5 && m.rotor==Rotor::Linear) {
                // AnalyzeVibrations projects just two rotations here. A
                // rounded linear input can have a small third rotation that
                // lies in the retained bending space by construction.
                const Eigen::Vector3d axis=m.axes.col(0);
                if (!axis.allFinite() || std::abs(axis.squaredNorm()-1.)>1.e-8)
                    throw std::invalid_argument("Invalid linear rotor axis.");
                rotations-=axis*(axis.transpose()*rotations).eval();
            }
            if (translations.cwiseAbs().maxCoeff() > 1.e-8*std::sqrt(mass.sum()) ||
                rotations.cwiseAbs().maxCoeff() > 1.e-8*std::sqrt(radius2))
                throw std::invalid_argument("Normal modes do not match the molecular frame.");
        };
        checkFrame(G,g);
        checkFrame(E,e);
        const Eigen::Matrix3d cross = G * mass.asDiagonal() * E.transpose();
        Eigen::JacobiSVD<Eigen::Matrix3d,Eigen::ComputeFullU | Eigen::ComputeFullV> svd(cross);
        if (svd.info() != Eigen::Success || !(svd.singularValues()[0] > 0.))
            throw std::runtime_error("Molecular frame alignment failed.");
        DuschinskyTransform t;
        // Weighted Kabsch fit. Only a proper spatial rotation is allowed.
        // Arbitrary signs of individual mode columns remain free.
        Eigen::Matrix3d U = svd.matrixU();
        if (U.determinant() * svd.matrixV().determinant() < 0.) U.col(2) *= -1.;
        t.rotation = U * svd.matrixV().transpose();
        t.translation = cg - t.rotation * ce;
        MatrixXd aligned(3*n,count);
        VectorXd difference(3*n);
        for (Eigen::Index i = 0; i < n; ++i) {
            aligned.middleRows(3*i,3) = t.rotation * e.modes.middleRows(3*i,3);
            difference.segment<3>(3*i) = std::sqrt(mass[i]) * (G.col(i) - t.rotation*E.col(i));
        }
        t.J = aligned.transpose() * g.modes;
        t.K = aligned.transpose() * difference;
        t.groundOmega = g.frequenciesCm / Spectral::wavenumberPerHartree;
        t.excitedOmega = e.frequenciesCm / Spectral::wavenumberPerHartree;
        return t;
    }

    namespace {
        // Enumerate occupation vectors in ascending total excitation. Every
        // single-quantum lowering therefore refers to a previously solved row.
        int occupationCount(int modes, int quanta)
        {
            if (quanta < 0 || quanta > 512) throw std::invalid_argument("Invalid total vibrational quantum cutoff.");
            long long count = 1;
            for (int i = 1; i <= quanta; ++i) {
                count = count*(modes+i)/i;
                if (count > 100000 || count*modes > 2000000)
                    throw std::length_error("Too many vibrational states. Reduce the total quantum cutoff.");
            }
            return static_cast<int>(count);
        }

        Eigen::MatrixXi occupations(Eigen::MatrixXi& table, int n, int count, const std::atomic_bool* cancel)
        {
            table = Eigen::MatrixXi::Zero(count,n);
            Eigen::MatrixXi lower = Eigen::MatrixXi::Constant(count,n,-1);
            std::map<std::vector<int>,int> indices;
            int next = 1;
            for (int i = 0; i < count; ++i) {
                checkCancel(cancel);
                std::vector<int> key(n);
                int last = 0;
                for (int k = 0; k < n; ++k)
                    if ((key[k] = table(i,k)) > 0) last = k;
                indices.emplace(key,i);
                for (int k = 0; k <= last; ++k) {
                    if (!key[k]) continue;
                    --key[k];
                    lower(i,k) = indices.at(key);
                    ++key[k];
                }
                for (int k = last; next < count && k < n; ++k) {
                    table.row(next) = table.row(i);
                    ++table(next,k);
                    ++next;
                }
            }
            return lower;
        }
    }

    std::size_t VibronicStateCount(int modes, int maxQuanta, bool mixModes)
    {
        if (modes < 1 || maxQuanta < 0 || maxQuanta > 10000)
            throw std::invalid_argument("Invalid mode count or vibrational quantum cutoff.");
        if (mixModes) {
            if (modes > 256) throw std::length_error("At most 256 coupled vibrational modes.");
            return occupationCount(modes,maxQuanta);
        }
        if (!maxQuanta) return 1;
        constexpr auto ceiling = (std::numeric_limits<std::size_t>::max)();
        std::size_t count = 1;
        for (int i = 0; i < modes; ++i) {
            if (count > ceiling / (maxQuanta+1)) return ceiling;
            count *= maxQuanta+1;
        }
        return count;
    }

    FranckCondonTable FranckCondonFactors(const DuschinskyTransform& t, int maxGroundQuanta,
        int maxExcitedQuanta, const std::atomic_bool* cancel)
    {
        checkCancel(cancel);
        const auto n = t.K.size();
        if (!n || n > 256 || t.J.rows() != n || t.J.cols() != n || t.groundOmega.size() != n ||
            t.excitedOmega.size() != n || !t.J.allFinite() || !t.K.allFinite() ||
            !t.groundOmega.allFinite() || !t.excitedOmega.allFinite() ||
            t.groundOmega.minCoeff() <= 0. || t.excitedOmega.minCoeff() <= 0.)
            throw std::invalid_argument("Invalid Duschinsky transform or too many coupled modes.");
        const int ng = occupationCount(int(n),maxGroundQuanta);
        const int ne = occupationCount(int(n),maxExcitedQuanta);
        if (static_cast<long long>(ng)*ne > 1000000)
            throw std::length_error("Too many Franck-Condon pairs. Reduce the total quantum cutoffs.");

        // Dimensionless normal coordinates y = A*x + b. Integrate the product
        // of the two harmonic-oscillator generating functions over x. Keep
        // sqrt(|det A|) for normalization even when the projected J is not
        // quite orthogonal because the two tangent spaces differ.
        const VectorXd root = t.excitedOmega.cwiseSqrt();
        const MatrixXd A = root.asDiagonal() * t.J * t.groundOmega.cwiseSqrt().cwiseInverse().asDiagonal();
        const VectorXd b = root.asDiagonal() * t.K;
        Eigen::JacobiSVD<MatrixXd> svd(A);
        if (svd.info() != Eigen::Success || svd.singularValues().minCoeff() <= 1.e-10 * svd.singularValues()[0])
            throw std::runtime_error("Vibrational frames have a singular overlap.");
        MatrixXd T(2*n,n);
        T.topRows(n).setIdentity();
        T.bottomRows(n) = A;
        Eigen::LLT<MatrixXd> chol(T.transpose()*T);
        if (chol.info() != Eigen::Success) throw std::runtime_error("Vibrational overlap metric failed.");
        // Generating function F00 exp(linear.t + t^T quadratic t / 2).
        const MatrixXd quadratic = 2.*T*chol.solve(T.transpose()) - MatrixXd::Identity(2*n,2*n);
        VectorXd center = -T * chol.solve(A.transpose()*b);
        center.tail(n) += b;
        const VectorXd linear = std::sqrt(2.)*center;
        const double logVacuum = .5 * (n*std::log(2.) + svd.singularValues().array().log().sum()
            - center.squaredNorm()) - chol.matrixLLT().diagonal().array().log().sum();

        FranckCondonTable out;
        const auto lg = occupations(out.groundQuanta,int(n),ng,cancel);
        const auto le = occupations(out.excitedQuanta,int(n),ne,cancel);
        out.groundEnergies = out.groundQuanta.cast<double>() * t.groundOmega;
        out.excitedEnergies = out.excitedQuanta.cast<double>() * t.excitedOmega;
        auto& f = out.amplitudes;
        f.resize(ng,ne);
        f(0,0) = std::exp(logVacuum);
        if (f(0,0) == 0.) throw std::runtime_error("Vibrational vacuum overlap underflow.");
        for (int j = 0; j < ne; ++j) {
            for (int i = j ? 0 : 1; i < ng; ++i) {
                checkCancel(cancel);
                Eigen::Index k;
                const int quanta = j ? out.excitedQuanta.row(j).maxCoeff(&k) : out.groundQuanta.row(i).maxCoeff(&k);
                const int a = j ? i : lg(i,k), bIndex = j ? le(j,k) : 0;
                const auto row = j ? n+k : k;
                double value = linear[row] * f(a,bIndex);
                for (int p = 0; p < n; ++p) {
                    if (lg(a,p) >= 0)
                        value += quadratic(row,p) * std::sqrt(double(out.groundQuanta(a,p))) * f(lg(a,p),bIndex);
                    if (le(bIndex,p) >= 0)
                        value += quadratic(row,n+p) * std::sqrt(double(out.excitedQuanta(bIndex,p))) * f(a,le(bIndex,p));
                }
                f(i,j) = value / std::sqrt(double(quanta));
            }
        }
        if (!f.allFinite()) throw std::runtime_error("Invalid vibrational overlaps.");
        out.factors = f.array().square();
        return out;
    }

    static void validateBand(const FranckCondonTable& table, double zeroZeroHartree, double dipoleStrength)
    {
        const auto& f = table.factors;
        if (!(zeroZeroHartree > 0. && dipoleStrength >= 0. && std::isfinite(zeroZeroHartree + dipoleStrength)) ||
            !f.size() || f.rows() != table.groundEnergies.size() || f.cols() != table.excitedEnergies.size() ||
            !f.allFinite() || f.minCoeff() < 0. || !table.groundEnergies.allFinite() || !table.excitedEnergies.allFinite())
            throw std::invalid_argument("Invalid Franck-Condon band data.");
    }

    std::vector<Spectral::WeightedLine> DuschinskyAbsorption(const FranckCondonTable& table, double zeroZeroHartree,
        double dipoleStrength)
    {
        validateBand(table,zeroZeroHartree,dipoleStrength);
        std::vector<Spectral::WeightedLine> lines;
        for (Eigen::Index j = 0; j < table.factors.cols(); ++j) {
            const double energy = zeroZeroHartree + table.excitedEnergies[j] - table.groundEnergies[0];
            if (energy > 0. && table.factors(0,j) > 0.)
                lines.push_back({energy,absorptionWeight(energy,table.factors(0,j)*dipoleStrength)});
        }
        return lines;
    }

    std::vector<Spectral::WeightedLine> DuschinskyEmission(const FranckCondonTable& table, double zeroZeroHartree,
        double dipoleStrength, bool radiantPower, const VectorXd& upperPopulations)
    {
        validateBand(table,zeroZeroHartree,dipoleStrength);
        const auto& f = table.factors;
        VectorXd population = upperPopulations;
        if (!population.size()) population = VectorXd::Unit(f.cols(),0);
        if (population.size() != f.cols() || !population.allFinite() || population.minCoeff() < 0. ||
            !std::isfinite(population.sum()) || !(population.sum() > 0.))
            throw std::invalid_argument("Invalid upper vibrational populations.");
        population /= population.sum();
        std::vector<Spectral::WeightedLine> lines;
        for (int j = 0; j < f.cols(); ++j) {
            if (population[j] == 0.) continue;
            for (int i = 0; i < f.rows(); ++i) {
                const double e = zeroZeroHartree + table.excitedEnergies[j] - table.groundEnergies[i];
                if (e > 0. && f(i,j) > 0.)
                    lines.push_back({e,emissionWeight(e,population[j]*dipoleStrength*f(i,j),radiantPower)});
            }
        }
        return lines;
    }
}
