#include "Anharmonic.h"
#include "Constants.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <mutex>
#include <numeric>
#include <sstream>
#include <stdexcept>

namespace HartreeFock {
namespace {
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    using Eigen::Vector4d;
    using Spectral::wavenumberPerHartree;
    using Point = std::array<int,maxAnharmonicModes>;

    void check(const std::atomic_bool* cancel)
    {
        if (cancel && *cancel) throw std::runtime_error("Anharmonic force field calculation cancelled.");
    }

    // Keep the frame, phase, frequency factors and electronic anchor fixed
    // for the whole grid. A unit increment of q_i = sqrt(omega_i) Q_i moves
    // the nuclei by L_i / sqrt(M omega_i) bohr.
    MatrixXd directions(const DerivativeResult& eq, const NormalModes& m, AnharmonicField& f)
    {
        const auto d=eq.center.coordinates.size(), count=m.frequenciesCm.size();
        if (eq.gradient.size()!=d || !eq.gradient.allFinite() || eq.gradient.cwiseAbs().maxCoeff()>=1.e-5 ||
            m.imaginary || m.marginal || m.borderlineLinear || !count || !m.frequenciesCm.allFinite() ||
            m.frequenciesCm.minCoeff()<=0.)
            throw std::invalid_argument("Anharmonic IR requires a stationary minimum with well-resolved modes.");
        if (m.cartesianModes.rows()!=d || m.cartesianModes.cols()!=count || !m.cartesianModes.allFinite() ||
            m.modes.rows()!=d || m.modes.cols()!=count || !m.modes.allFinite() ||
            3*m.massesU.size()!=d || !m.massesU.allFinite() || m.massesU.minCoeff()<=0. ||
            eq.hessian.rows()!=d || eq.hessian.cols()!=d || !eq.hessian.allFinite() ||
            eq.dipoleJacobian.rows()!=3 || eq.dipoleJacobian.cols()!=d || !eq.dipoleJacobian.allFinite() ||
            eq.center.dipoleSource==DipoleSource::Unavailable || !eq.center.dipole.allFinite())
            throw std::invalid_argument("Anharmonic IR requires matching normal modes, Hessian and dipole response.");
        if (f.modes.empty()) {
            if (count>maxAnharmonicModes)
                throw std::length_error("Select a smaller set of active modes for anharmonic IR.");
            f.modes.resize(count);
            std::iota(f.modes.begin(),f.modes.end(),0);
        }
        const int n=int(f.modes.size());
        f.frequenciesCm.resize(n);
        MatrixXd axes(d,n), lifted(d,n);
        for (int i=0;i<n;++i) {
            const int k=f.modes[i];
            if (k>=count) throw std::invalid_argument("Active vibrational mode is out of range.");
            f.frequenciesCm[i]=m.frequenciesCm[k];
            axes.col(i)=m.cartesianModes.col(k);
            lifted.col(i)=m.modes.col(k);
        }
        if (!(lifted.transpose()*lifted).isApprox(MatrixXd::Identity(n,n),1.e-8))
            throw std::invalid_argument("Expected orthonormal mass-weighted modes.");
        for (Eigen::Index a=0;a<m.massesU.size();++a)
            lifted.middleRows(3*a,3)/=std::sqrt(ElectronMassesPerU*m.massesU[a]);
        if (!axes.isApprox(lifted,1.e-8))
            throw std::invalid_argument("Normal modes do not match isotope masses.");
        axes=axes*(f.frequenciesCm/wavenumberPerHartree).array().sqrt().inverse().matrix().asDiagonal();
        const MatrixXd projected=wavenumberPerHartree*axes.transpose()*eq.hessian*axes;
        if (!projected.isApprox(f.frequenciesCm.asDiagonal().toDenseMatrix(),1.e-7))
            throw std::invalid_argument("Normal modes do not match the equilibrium Hessian.");
        f.dipole1=eq.dipoleJacobian*axes;
        return axes;
    }

    // Central differences for a run of one to four equal indices. Repeated
    // indices use their own stencil, so the pure fourth derivative uses
    // only the center and +/-1, +/-2, not displacements out to +/-4.
    constexpr double weights[][5]={
        {0.,0.,1.,0.,0.},
        {0.,-.5,0.,.5,0.},
        {0.,1.,-2.,1.,0.},
        {-.5,1.,0.,-1.,.5},
        {1.,-4.,6.,-4.,1.}
    };

    class Grid {
        const SurfaceSpec& s;
        const DerivativeResult& eq;
        const MatrixXd& axes;
        AnharmonicField& stats;
        const std::atomic_bool* cancel;
        const double unit;
        // Store only projected derivatives or total energy and moment,
        // never the electronic wavefunctions of displaced geometries.
        std::map<Point,MatrixXd> cache;
        DerivativeRequest response;
        SurfaceSpec displaced,energyOnly;
        std::mutex results;

        MatrixXd project(const DerivativeResult& result) const
        {
            const auto n=axes.cols();
            MatrixXd sample(n+3,n);
            sample.topRows(n)=wavenumberPerHartree*axes.transpose()*result.hessian*axes;
            sample.bottomRows(3)=result.dipoleJacobian*axes;
            return sample;
        }

        void sample(const Point& offsets, bool dipole,const std::atomic_bool* stop)
        {
            check(stop);
            const VectorXd delta=unit*axes*Eigen::Map<const Eigen::VectorXi>(offsets.data(),axes.cols()).cast<double>();
            const VectorXd x=eq.center.coordinates+delta;
            try {
                if (!delta.allFinite() || delta.isZero(0.) || !(x-eq.center.coordinates).isApprox(delta,1.e-7))
                    throw std::runtime_error("Unresolvable displacement in normal coordinates.");
                if (stats.numerical) {
                    const auto p=EvaluateSurface(dipole ? displaced : energyOnly,x,&eq.center,stop);
                    if (dipole && p.dipoleSource!=eq.center.dipoleSource)
                        throw std::runtime_error("Dipole model changed during force field generation.");
                    std::lock_guard lock(results);
                    cache[offsets]=Vector4d(p.totalHartree,p.dipole.x(),p.dipole.y(),p.dipole.z());
                    stats.field.include(p.field);
                    stats.minOverlap=(std::min)(stats.minOverlap,p.stateOverlap);
                    stats.maxResidual=(std::max)(stats.maxResidual,p.residual);
                } else {
                    const auto r=DifferentiateTrial(displaced,x,eq.center,response,stop);
                    const auto data=project(r);
                    std::lock_guard lock(results);
                    cache[offsets]=data;
                    stats.minOverlap=(std::min)(stats.minOverlap,r.minimumStateOverlap);
                    stats.maxResidual=(std::max)(stats.maxResidual,r.maxResidual);
                }
            } catch (const std::exception& e) {
                std::ostringstream message;
                message<<"Anharmonic displacement failed";
                for (int i=0;i<axes.cols();++i)
                    if (offsets[i]) message<<"   q("<<stats.modes[i]+1<<") = "<<offsets[i]*unit;
                message<<". "<<e.what();
                throw std::runtime_error(message.str());
            }
        }

    public:
        Grid(const SurfaceSpec& spec, const DerivativeResult& center, const MatrixXd& transform,
             AnharmonicField& field, const std::atomic_bool* stop, double step)
            : s(spec),eq(center),axes(transform),stats(field),cancel(stop),unit(step),
              displaced(spec),energyOnly(spec)
        {
            // Only the outer grid schedules jobs, including for numerical
            // moments that themselves require multiple independent fields.
            displaced.jobs=energyOnly.jobs=1;
            displaced.progress=energyOnly.progress={};
            energyOnly.dipoleMethod=DipoleMethod::Default;
            response.gradient=DerivativeMethod::None;
            response.hessian=response.dipoleJacobian=DerivativeMethod::Analytical;
            const auto& p=eq.center;
            if (stats.numerical)
                cache[{}]=Vector4d(p.totalHartree,p.dipole.x(),p.dipole.y(),p.dipole.z());
            else if (eq.step) {
                // A numerical center would contaminate second differences
                // of analytical response matrices by an error of order 1/h².
                const auto exact=Differentiate(s,p,response,cancel);
                cache[{}]=project(exact);
                stats.evaluations+=exact.evaluations;
                stats.maxResidual=exact.maxResidual;
                stats.minOverlap=exact.minimumStateOverlap;
            } else cache[{}]=project(eq);
        }

        // Use the very same stencil both to identify unique displacements
        // and to reduce their samples in the original deterministic order.
        template<class Visit>
        void stencil(const Point& powers,int stride,Visit visit) const
        {
            Point offsets{};
            auto accumulate=[&](auto&& self,int i,double factor)->void {
                while (i<axes.cols() && !powers[i]) ++i;
                if (i==axes.cols()) {
                    visit(offsets,factor);
                    return;
                }
                for (int k=-2;k<=2;++k) {
                    const double w=weights[powers[i]][k+2];
                    if (w==0.) continue;
                    offsets[i]=stride*k;
                    self(self,i+1,w*factor);
                }
                offsets[i]=0;
            };
            accumulate(accumulate,0,1.);
        }

        void prepare(bool extrapolate)
        {
            // Enumerate all symmetric index combinations of order 2..4
            // (energy) or 1..2 (response). Union the full and half grids.
            // If any stencil needs the dipole, evaluate it at this point.
            std::map<Point,bool> wanted;
            Point powers{};
            const int first=stats.numerical ? 2 : 1,last=stats.numerical ? 4 : 2;
            auto plan=[&](auto&& self,int start,int order)->void {
                if (order>=first) for (int stride=1;stride<=(extrapolate ? 2 : 1);++stride)
                    stencil(powers,stride,[&](const Point& offsets,double) {
                        if (offsets!=Point{}) wanted[offsets]|=order<4;
                    });
                if (order==last) return;
                for (int i=start;i<axes.cols();++i) {
                    ++powers[i];
                    self(self,i,order+1);
                    --powers[i];
                }
            };
            plan(plan,0,0);
            std::vector<std::pair<Point,bool>> jobs(wanted.begin(),wanted.end());
            // Schedule costlier correlated moments first to avoid a tail
            // of field probes after most workers have finished.
            std::stable_partition(jobs.begin(),jobs.end(),[](const auto& task) { return task.second; });
            RunSurfaceJobs(s.jobs,jobs.size(),SurfaceJobBytes(s,!stats.numerical),
                "Anharmonic displacements",s.progress,cancel,
                [&](std::size_t k,const std::atomic_bool* stop) {
                    sample(jobs[k].first,jobs[k].second,stop);
                });
            stats.evaluations+=jobs.size();
        }

        MatrixXd derivative(std::initializer_list<int> indices, int stride) const
        {
            check(cancel);
            Point powers{};
            for (int i:indices) ++powers[i];
            const auto& reference=cache.at({});
            MatrixXd sum=MatrixXd::Zero(reference.rows(),reference.cols());
            stencil(powers,stride,[&](const Point& offsets,double factor) {
                // Remove the common electronic energy before summing.
                sum+=factor*(cache.at(offsets)-reference);
            });
            sum/=std::pow(unit*stride,int(indices.size()));
            if (!sum.allFinite()) throw std::runtime_error("Nonfinite normal-coordinate derivative.");
            return sum;
        }
    };

    void generate(Grid& grid, int stride, AnharmonicField& field)
    {
        const int n=int(field.modes.size());
        field.cubicCm.resize(n,n*n);
        field.quarticCm.resize(n*n,n*n);
        field.dipole2.resize(3,n*n);
        field.dipole3.resize(3,n*n*n);

        // At HF the upper n rows are the projected Hessian and the last
        // three are the projected dipole Jacobian. Every permutation of
        // the differentiated indices estimates the same symmetric tensor.
        std::vector<MatrixXd> first(n), second(n*n);
        if (!field.numerical) for (int i=0;i<n;++i) {
            first[i]=grid.derivative({i},stride);
            for (int j=i;j<n;++j) {
                second[i*n+j]=grid.derivative({i,j},stride);
                if (i!=j) second[j*n+i]=second[i*n+j];
            }
        }
        for (int i=0;i<n;++i) for (int j=i;j<n;++j) {
            Eigen::Vector3d mu;
            if (field.numerical) mu=grid.derivative({i,j},stride).bottomRows(3);
            else mu=.5*(first[i].col(j).tail<3>()+first[j].col(i).tail<3>());
            field.dipole2.col(i*n+j)=field.dipole2.col(j*n+i)=mu;
            for (int k=j;k<n;++k) {
                double cubic;
                if (field.numerical) {
                    const Vector4d d=grid.derivative({i,j,k},stride);
                    cubic=wavenumberPerHartree*d[0];
                    mu=d.tail<3>();
                } else {
                    cubic=(first[i](j,k)+first[j](i,k)+first[k](i,j))/3.;
                    mu=(second[i*n+j].col(k).tail<3>()+second[i*n+k].col(j).tail<3>()+
                        second[j*n+k].col(i).tail<3>())/3.;
                }
                std::array<int,3> t{i,j,k};
                do {
                    field.cubicCm(t[0],t[1]*n+t[2])=cubic;
                    field.dipole3.col((t[0]*n+t[1])*n+t[2])=mu;
                } while (std::next_permutation(t.begin(),t.end()));
            }
        }
        // Sample fourth derivatives last. The remaining points need only
        // energies, avoiding unnecessary correlated dipoles and field probes.
        for (int i=0;i<n;++i) for (int j=i;j<n;++j)
            for (int k=j;k<n;++k) for (int l=k;l<n;++l) {
                const double quartic=field.numerical ?
                    wavenumberPerHartree*grid.derivative({i,j,k,l},stride)(0,0) :
                    (second[i*n+j](k,l)+second[i*n+k](j,l)+second[i*n+l](j,k)+
                     second[j*n+k](i,l)+second[j*n+l](i,k)+second[k*n+l](i,j))/6.;
                std::array<int,4> t{i,j,k,l};
                do {
                    field.quarticCm(t[0]*n+t[1],t[2]*n+t[3])=quartic;
                } while (std::next_permutation(t.begin(),t.end()));
            }
    }
}

void ValidateForceFieldOptions(const ForceFieldOptions& options)
{
    if (!(options.step>=.01 && options.step<=.5))
        throw std::invalid_argument("Use a dimensionless normal-coordinate step between 0.01 and 0.5.");
    if (options.modes.size()>maxAnharmonicModes)
        throw std::length_error("Too many active modes for anharmonic IR.");
    auto active=options.modes;
    std::sort(active.begin(),active.end());
    if ((!active.empty() && active.front()<0) || std::adjacent_find(active.begin(),active.end())!=active.end())
        throw std::invalid_argument("Supply distinct, valid active normal mode indices.");
}

AnharmonicField BuildAnharmonicField(const SurfaceSpec& spec, const DerivativeResult& equilibrium,
    const NormalModes& modes, const ForceFieldOptions& options, const std::atomic_bool* cancel)
{
    check(cancel);
    ValidateForceFieldOptions(options);
    MoleculeAt(spec,equilibrium.center);
    AnharmonicField result;
    result.modes=options.modes;
    result.numerical=options.numerical || spec.method.has_value() || spec.scalarCorrection;
    const MatrixXd axes=directions(equilibrium,modes,result);
    Grid grid(spec,equilibrium,axes,result,cancel,options.step/(options.extrapolate ? 2. : 1.));
    grid.prepare(options.extrapolate);
    generate(grid,options.extrapolate ? 2 : 1,result);
    if (options.extrapolate) {
        AnharmonicField fine;
        fine.modes=result.modes;
        fine.numerical=result.numerical;
        generate(grid,1,fine);
        auto extrapolate=[](MatrixXd& coarse,const MatrixXd& half) {
            const double change=(half-coarse).cwiseAbs().maxCoeff();
            coarse=(4.*half-coarse)/3.;
            return change;
        };
        result.cubicChangeCm=extrapolate(result.cubicCm,fine.cubicCm);
        result.quarticChangeCm=extrapolate(result.quarticCm,fine.quarticCm);
        result.dipole2Change=extrapolate(result.dipole2,fine.dipole2);
        result.dipole3Change=extrapolate(result.dipole3,fine.dipole3);
    }
    check(cancel);
    if (!result.cubicCm.allFinite() || !result.quarticCm.allFinite() ||
        !result.dipole1.allFinite() || !result.dipole2.allFinite() || !result.dipole3.allFinite())
        throw std::runtime_error("Nonfinite anharmonic force field.");
    SetVibrationalAngularMomentum(result,modes);
    return result;
}
}
