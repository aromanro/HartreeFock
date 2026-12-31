#include "EnergySurface.h"
#include "Constants.h"
#include <Eigen/Eigenvalues>
#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <stdexcept>

namespace HartreeFock {
    namespace {
        using Eigen::Index;
        using Eigen::MatrixXd;
        using Eigen::VectorXd;

        // The electronic surface does not depend on isotopic masses. Scale the
        // rotational block by the molecular radius before determining its rank.
        MatrixXd internalProjector(const VectorXd& x)
        {
            const Index n=x.size()/3;
            const Eigen::Map<const Eigen::Matrix<double,3,Eigen::Dynamic>> xyz(x.data(),3,n);
            const Eigen::Vector3d center=xyz.rowwise().mean();
            const double radius=(xyz.colwise()-center).norm()/std::sqrt(double(n));
            MatrixXd rigid=MatrixXd::Zero(x.size(),6);
            for (Index i=0; i<n; ++i) {
                rigid.block<3,3>(3*i,0).setIdentity();
                if (radius>0.) {
                    const Eigen::Vector3d r=(xyz.col(i)-center)/radius;
                    rigid.block<3,3>(3*i,3) << 0., r.z(), -r.y(),
                        -r.z(), 0., r.x(), r.y(), -r.x(), 0.;
                }
            }
            Eigen::JacobiSVD<MatrixXd,Eigen::ComputeThinU> svd(rigid);
            if (svd.info()!=Eigen::Success) throw std::runtime_error("Rigid-motion projection failed.");
            svd.setThreshold(1.e-9);
            const auto occupied=svd.matrixU().leftCols(svd.rank());
            return MatrixXd::Identity(x.size(),x.size())-occupied*occupied.transpose();
        }

        double largestMove(const VectorXd& step)
        {
            double largest=0.;
            for (Index i=0; i<step.size(); i+=3)
                largest=(std::max)(largest,step.segment<3>(i).norm());
            return largest;
        }

        MatrixXd startingInverse(const SurfaceSpec& s, const Chemistry::Basis& basis,
            const VectorXd& x, const MatrixXd& projector, const std::atomic_bool* cancel)
        {
            if (!s.restricted || s.method==PostHFMethod::CIS || s.quantity!=CIScanQuantity::GroundTotal ||
                (s.method && IsCI(*s.method) && s.ci.twiceSpin>0))
                throw std::invalid_argument("RHF preconditioning requires a restricted ground state.");

            // This is a separate SCF solution. Never use its orbitals, energy or
            // gradient as the reference for a step on the requested surface.
            auto hf=s;
            hf.method.reset();
            hf.scalarCorrection=false;
            for (auto& atom:hf.molecule.atoms) {
                const auto* prototype=basis.FindAtomByZ(atom.Z);
                if (!prototype) throw std::invalid_argument("Missing element in the starting Hessian basis.");
                atom=*prototype;
            }
            DerivativeRequest request;
            request.hessian=DerivativeMethod::Analytical;
            const auto response=Differentiate(hf,x,request,cancel);
            Eigen::SelfAdjointEigenSolver<MatrixXd> solver(projector*response.hessian*projector);
            if (solver.info()!=Eigen::Success)
                throw std::runtime_error("Starting Hessian diagonalization failed.");

            // Away from equilibrium soft or unstable modes need a positive
            // curvature floor (hartree/bohr^2). Project rigid motion out again
            // after inversion so the floor cannot introduce translations or rotations.
            const VectorXd weights=solver.eigenvalues().cwiseMax(.05).cwiseInverse();
            const MatrixXd modes=projector*solver.eigenvectors();
            MatrixXd inverse=modes*weights.asDiagonal()*modes.transpose();
            if (!inverse.allFinite()) throw std::runtime_error("Invalid inverse starting Hessian.");
            return inverse;
        }
    }

    OptimizationResult OptimizeGeometry(const SurfaceSpec& requested, const OptimizationOptions& o,
        const std::atomic_bool* cancel, const SurfacePoint* initialAnchor)
    {
        auto positive=[](double v) { return v>0. && std::isfinite(v); };
        if (o.gradient==DerivativeMethod::None || o.gradient==DerivativeMethod::GradientDifference ||
            !positive(o.stepLimit) || !positive(o.gradientTolerance) || !positive(o.stepTolerance) ||
            !positive(o.energyTolerance) || o.maxIterations<1 || o.maxTrials<1)
            throw std::invalid_argument("Invalid geometry optimization settings.");
        DerivativeRequest derivative;
        derivative.gradient=o.gradient;
        derivative.step=o.differenceStep;
        derivative.extrapolate=o.extrapolate;
        ValidateDerivativeRequest(requested,derivative);
        // Only the accepted minimum needs a correlated permanent dipole.
        auto s=requested;
        s.dipoleMethod=DipoleMethod::Default;
        OptimizationResult out;
        const auto initial=CoordinatesBohr(s.molecule);
        auto first=initialAnchor ? DifferentiateTrial(s,initial,*initialAnchor,derivative,cancel)
                                 : Differentiate(s,initial,derivative,cancel);
        out.point=std::move(first.center);
        out.gradient=std::move(first.gradient);
        out.evaluations=first.evaluations;
        const bool retryOpenShell=!s.seedFromAnchor && !s.restricted && !s.method && !s.scalarCorrection &&
            (s.molecule.alphaElectrons!=s.molecule.betaElectrons || s.molecule.ElectronsNumber()%2!=0);
        MatrixXd projector=internalProjector(out.point.coordinates);
        MatrixXd inverse=projector;
        VectorXd g=projector*out.gradient;
        double deltaEnergy=0., move=0.;
        for (int iter=0; ; ++iter) {
            const double gmax=g.cwiseAbs().maxCoeff();
            out.history.push_back({out.point.coordinates,out.point.totalHartree,deltaEnergy,
                gmax,g.norm()/std::sqrt(double(g.size())),move,out.point.stateOverlap});
            if (o.progress) o.progress(out.history.back());
            if (cancel && *cancel) { out.diagnostic="Geometry optimization cancelled."; break; }
            if (gmax<o.gradientTolerance &&
                (!iter || move<=o.stepTolerance || std::abs(deltaEnergy)<=o.energyTolerance)) {
                out.converged=true;
                break;
            }
            if (iter==o.maxIterations) { out.diagnostic="Geometry iteration limit reached."; break; }

            if (!iter && o.preconditionerBasis) {
                if (s.progress) s.progress("Computing RHF starting Hessian for BFGS",0,0);
                if (cancel && *cancel) { out.diagnostic="Geometry optimization cancelled."; break; }
                try {
                    inverse=startingInverse(s,*o.preconditionerBasis,initial,projector,cancel);
                    out.preconditioned=true;
                } catch (const std::bad_alloc&) {
                    // The projected identity is already allocated. Keep the
                    // diagnostic short enough for inline string storage.
                    out.preconditionerDiagnostic="Out of memory.";
                } catch (const std::invalid_argument& e) {
                    out.preconditionerDiagnostic=e.what();
                } catch (const std::length_error& e) {
                    out.preconditionerDiagnostic=e.what();
                } catch (const std::runtime_error& e) {
                    out.preconditionerDiagnostic=e.what();
                }
                if (cancel && *cancel) {
                    out.preconditionerDiagnostic.clear();
                    out.diagnostic="Geometry optimization cancelled.";
                    break;
                }
                if (s.progress) s.progress("Optimizing geometry",0,0);
            }
            VectorXd direction=-projector*(inverse*g);
            if (!direction.allFinite() || g.dot(direction)>=0.) {
                direction=-g;
                inverse=projector;
            }
            const double maxMove=largestMove(direction);
            if (maxMove>o.stepLimit) direction*=o.stepLimit/maxMove;
            bool accepted=false;
            std::string failure;
            for (int trial=0; trial<o.maxTrials; ++trial) {
                if (cancel && *cancel) { out.diagnostic="Geometry optimization cancelled."; return out; }
                // A fresh UHF guess can jump to a different electronic state
                // even for an arbitrarily small step. Retry the full step
                // from the accepted orbitals before shortening it. Keep the
                // usual overlap and descent tests and the same trial budget.
                if (trial && !(retryOpenShell && trial==1)) direction*=.5;
                s.seedFromAnchor=requested.seedFromAnchor || (retryOpenShell && trial>0);
                try {
                    const VectorXd x=out.point.coordinates+direction;
                    const VectorXd actual=x-out.point.coordinates;
                    const double displacement=largestMove(actual);
                    if (!displacement && gmax>=o.gradientTolerance) {
                        failure="No representable descent step.";
                        ++out.rejectedSteps;
                        break;
                    }
                    const auto decreases=[&](double energy) {
                        const double change=energy-out.point.totalHartree;
                        if (change<=0. && change<=1.e-4*g.dot(actual)) return true;
                        // Two independently converged SCFs can differ by more
                        // than arithmetic roundoff, especially with a warm start.
                        // Never accept such a step outside the convergence region.
                        const double noise=2.*(s.useDIIS ? energyConvergenceDIIS : energyConvergence)
                            +8.*std::numeric_limits<double>::epsilon()*(std::max)(1.,std::abs(out.point.totalHartree));
                        return gmax<o.gradientTolerance && displacement<=o.stepTolerance &&
                            std::abs(change)<=(std::min)(o.energyTolerance,noise);
                    };
                    DerivativeResult next;
                    if (o.gradient==DerivativeMethod::Analytical) {
                        // Solve once so the accepted energy, state, and gradient
                        // all belong to the same SCF solution.
                        next=DifferentiateTrial(s,x,out.point,derivative,cancel);
                    } else {
                        // Screen the energy before paying for a full stencil.
                        auto point=EvaluateSurface(s,x,&out.point,cancel);
                        ++out.evaluations;
                        if (!decreases(point.totalHartree)) {
                            failure="Insufficient energy decrease.";
                            ++out.rejectedSteps;
                            continue;
                        }
                        next=Differentiate(s,point,derivative,cancel);
                    }
                    out.evaluations+=next.evaluations;
                    if (!decreases(next.center.totalHartree)) {
                        failure="Insufficient energy decrease.";
                        ++out.rejectedSteps;
                        continue;
                    }
                    auto tangent=internalProjector(x);
                    VectorXd nextG=tangent*next.gradient;
                    if (next.center.totalHartree>=out.point.totalHartree &&
                        !(nextG.cwiseAbs().maxCoeff()<o.gradientTolerance)) {
                        failure="Trial gradient exceeds tolerance.";
                        ++out.rejectedSteps;
                        continue;
                    }
                    const VectorXd step=tangent*actual, change=nextG-tangent*g;
                    const double curvature=step.dot(change);
                    // Project history into the new tangent space. Restore unit
                    // curvature along any newly available internal directions.
                    inverse=(tangent*(inverse-projector)*tangent+tangent).eval();
                    if (curvature>1.e-10*step.norm()*change.norm() && curvature>1.e-16) {
                        const VectorXd hy=inverse*change;
                        inverse.noalias()+=((1.+change.dot(hy)/curvature)*step*step.transpose()
                            -hy*step.transpose()-step*hy.transpose())/curvature;
                    }
                    if (!inverse.allFinite()) inverse=tangent;
                    // Commit the state and geometry only after the entire trial
                    // (including any displaced points) has succeeded.
                    projector=std::move(tangent);
                    g=std::move(nextG);
                    deltaEnergy=next.center.totalHartree-out.point.totalHartree;
                    out.point=std::move(next.center);
                    out.gradient=std::move(next.gradient);
                    move=displacement;
                    accepted=true;
                    break;
                } catch (const std::runtime_error& e) {
                    failure=e.what();
                } catch (const std::invalid_argument& e) {
                    failure=e.what();
                }
                if (cancel && *cancel) { out.diagnostic="Geometry optimization cancelled."; return out; }
                ++out.rejectedSteps;
            }
            if (!accepted) {
                out.diagnostic="Geometry line search exhausted. "+failure;
                break;
            }
        }
        if (out.converged && requested.dipoleMethod!=DipoleMethod::Default) {
            auto finalPoint=EvaluateSurface(requested,out.point.coordinates,&out.point,cancel);
            ++out.evaluations;
            if (std::abs(finalPoint.totalHartree-out.point.totalHartree)>1.e-9)
                throw std::runtime_error("Dipole calculation changed the optimized energy.");
            finalPoint.stateOverlap=(std::min)(finalPoint.stateOverlap,out.point.stateOverlap);
            out.point=std::move(finalPoint);
        }
        return out;
    }
}
