#include "Anharmonic.h"
#include <atomic>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace {
    using namespace HartreeFock;
    void require(bool test,const char* message) {
        if (!test) throw std::runtime_error(message);
    }

    struct Monitor {
        std::thread::id owner=std::this_thread::get_id();
        std::size_t done=0,total=0,stages=0;
        void operator()(const std::string& stage,std::size_t count,std::size_t n) {
            require(owner==std::this_thread::get_id() && !stage.empty() && count<=n,
                    "Invalid job progress thread or count");
            if (!count) {
                require(done==total,"New stage before completion");
                total=n;
                ++stages;
            } else require(n==total && count>done,"Out-of-order job progress");
            done=count;
        }
    };

    void scheduling() {
        require(SurfaceJobCount(1,8,1.)==1 && SurfaceJobCount(0,0,1.)==0 &&
                SurfaceJobCount(0,8,(std::numeric_limits<double>::max)())==1,
                "Surface concurrency ignored a resource bound");
        Monitor monitor;
        std::vector<int> visits(37);
        RunSurfaceJobs(3,visits.size(),1.,"Test",std::ref(monitor),nullptr,
            [&](std::size_t i,const std::atomic_bool*) { ++visits.at(i); });
        for (auto v:visits) require(v==1,"Duplicate or missing surface task");
        require(monitor.done==visits.size(),"Missing final progress");

        std::atomic_bool cancel{false};
        bool stopped=false;
        try {
            RunSurfaceJobs(2,10,1.,"Cancel",
                [&](const std::string&,std::size_t n,std::size_t) { if (n) cancel=true; },
                &cancel,[](std::size_t,const std::atomic_bool*) {});
        } catch (const std::runtime_error&) { stopped=true; }
        require(stopped && cancel,"Ignored cancellation from progress");
        bool failure=false;
        try {
            RunSurfaceJobs(2,8,1.,"Failure",{},nullptr,[](std::size_t i,const std::atomic_bool*) {
                if (i==1) throw std::domain_error("test worker failure");
            });
        } catch (const std::domain_error&) { failure=true; }
        require(failure,"Lost surface worker exception");
    }
}

void RunSurfaceParallelTests()
{
    scheduling();
    // Two primitive functions suffice to compare complete stencils, including
    // the field probes inside individual correlated dipole calculations.
    Chemistry::Basis basis;
    std::istringstream input("H S\n .55 1\nEND\n");
    basis.Load(input);
    std::istringstream xyz("2\nH2\nH 0 0 0\nH 0 0 1.4\n");
    SurfaceSpec s;
    s.molecule=ReadXYZ(xyz,basis,GeometryUnit::Bohr);
    const auto x=CoordinatesBohr(s.molecule);
    DerivativeRequest request;
    request.extrapolate=true;
    request.gradient=request.hessian=request.dipoleJacobian=DerivativeMethod::Numerical;
    const auto serial=Differentiate(s,x,request);
    Monitor monitor;
    s.jobs=3;
    s.progress=std::ref(monitor);
    const auto parallel=Differentiate(s,x,request);
    require(serial.gradient==parallel.gradient && serial.hessian==parallel.hessian &&
            serial.dipoleJacobian==parallel.dipoleJacobian &&
            serial.minimumStateOverlap==parallel.minimumStateOverlap &&
            serial.evaluations==parallel.evaluations && serial.evaluations==145 &&
            monitor.stages==2 && monitor.done==72,"Parallel Cartesian finite differences");

    const Eigen::VectorXd grid=Eigen::VectorXd::LinSpaced(11,1.15,1.7);
    auto single=s;
    single.jobs=1;
    single.progress={};
    for (bool tracked:{false,true}) {
        s.seedFromAnchor=single.seedFromAnchor=tracked;
        const auto a=ScanDiatomic(single,grid);
        const auto b=ScanDiatomic(s,grid);
        require(a.lowerHartree==b.lowerHartree && a.permanentDipole==b.permanentDipole &&
                a.stateOverlap==b.stateOverlap && monitor.done==11,
                "Parallel or seeded radial scan lost state continuity");
    }
    s.seedFromAnchor=false;
    request.hessian=DerivativeMethod::GradientDifference;
    const auto semi=Differentiate(s,x,request);
    require(semi.evaluations==25 && (semi.hessian-serial.hessian).norm()<1.e-6,
            "Parallel gradient differences");

    const auto optimized=OptimizeGeometry(s);
    require(optimized.converged,"Surface parallel test minimum");
    request.gradient=request.hessian=request.dipoleJacobian=DerivativeMethod::Analytical;
    const auto eq=Differentiate(s,optimized.point,request);
    const auto modes=AnalyzeVibrations(MoleculeAt(s,eq.center),eq.hessian,eq.dipoleJacobian);
    for (bool numerical:{false,true}) {
        ForceFieldOptions options;
        options.numerical=numerical;
        options.extrapolate=true;
        auto one=s;
        one.jobs=1;
        one.progress={};
        const auto first=BuildAnharmonicField(one,eq,modes,options);
        const auto second=BuildAnharmonicField(s,eq,modes,options);
        require(first.cubicCm==second.cubicCm && first.quarticCm==second.quarticCm &&
                first.dipole2==second.dipole2 && first.dipole3==second.dipole3 &&
                first.evaluations==second.evaluations && monitor.done==second.evaluations,
                "Parallel normal-coordinate grid");
    }
    s.method=PostHFMethod::MP2;
    s.dipoleMethod=DipoleMethod::FiniteField;
    const auto multi=EvaluateSurface(s,x);
    require(monitor.done==12 && multi.field.evaluations==12,"Finite-field progress");
    s.jobs=1;
    s.progress={};
    const auto one=EvaluateSurface(s,x);
    require(multi.dipole==one.dipole && multi.field.maximumChange==one.field.maximumChange,
            "Parallel finite-field dipole");
}
