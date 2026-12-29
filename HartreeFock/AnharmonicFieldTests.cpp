#include "Anharmonic.h"
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace {
    using namespace HartreeFock;

    void require(bool test,const char* message)
    {
        if (!test) throw std::runtime_error(message);
    }

    template<class F>
    void reject(F action)
    {
        try { action(); }
        catch (const std::exception&) { return; }
        throw std::runtime_error("Invalid or cancelled force field calculation was accepted.");
    }

    void checkWater(const Chemistry::Basis& basis)
    {
        SurfaceSpec spec;
        std::istringstream input("3\nwater\nO 0 0 0\nH 1.4 1.1 0\nH -1.4 1.1 0\n");
        spec.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr);
        const auto optimized=OptimizeGeometry(spec);
        require(optimized.converged,"Water equilibrium for anharmonic force field.");
        DerivativeRequest request;
        request.hessian=request.dipoleJacobian=DerivativeMethod::Analytical;
        const auto eq=Differentiate(spec,optimized.point,request);
        const auto mol=MoleculeAt(spec,eq.center);
        const auto modes=AnalyzeVibrations(mol,eq.hessian,eq.dipoleJacobian);
        ForceFieldOptions options;
        options.step=.2;
        options.extrapolate=true;
        const auto response=BuildAnharmonicField(spec,eq,modes,options);
        require(response.modes==std::vector<int>({0,1,2}) && !response.numerical && response.evaluations==36 &&
            response.minOverlap>.9 && response.maxResidual<1.e-6 &&
            response.cubicChangeCm>0. && response.quarticChangeCm>0. &&
            response.dipole2Change>0. && response.dipole3Change>0.,
            "Missing field diagnostics or redundant normal-coordinate response solves.");
        const auto& f=response;
        require(f.cubicCm.norm()>1. && f.quarticCm.norm()>1. &&
            f.dipole2.norm()>1.e-6 && f.dipole3.norm()>1.e-7,
            "Missing mechanical or electrical anharmonicity.");
        for (int i=0;i<3;++i) {
            const double omega=modes.frequenciesCm[i]/Spectral::wavenumberPerHartree;
            require((f.dipole1.col(i)*std::sqrt(omega)-modes.dipoleDerivatives.col(i)).norm()<1.e-12,
                "Dimensionless normal coordinate dipole scale.");
            for (int j=0;j<3;++j) for (int k=0;k<3;++k) {
                require(f.cubicCm(i,3*j+k)==f.cubicCm(k,3*i+j) &&
                    f.dipole3.col(9*i+3*j+k)==f.dipole3.col(9*k+3*i+j),
                    "Cubic force or dipole permutation symmetry.");
                for (int l=0;l<3;++l)
                    require(f.quarticCm(3*i+j,3*k+l)==f.quarticCm(3*l+k,3*i+j),
                        "Quartic force permutation symmetry.");
            }
        }

        // Independently differentiate total energies and fixed-frame
        // permanent moments. This exercises pure and mixed displacements.
        options.numerical=true;
        const auto direct=BuildAnharmonicField(spec,eq,modes,options);
        const double cubic=(direct.cubicCm-f.cubicCm).cwiseAbs().maxCoeff();
        const double quartic=(direct.quarticCm-f.quarticCm).cwiseAbs().maxCoeff();
        const double quadraticDipole=(direct.dipole2-f.dipole2).cwiseAbs().maxCoeff();
        const double cubicDipole=(direct.dipole3-f.dipole3).cwiseAbs().maxCoeff();
        std::cout<<"Water field max differences, cubic / quartic (cm^-1), dipole 2 / 3 (au) "
            <<cubic<<" "<<quartic<<" "<<quadraticDipole<<" "<<cubicDipole<<'\n';
        require(direct.numerical && direct.evaluations==106 &&
            cubic<.01 && quartic<.03 && quadraticDipole<1.e-6 && cubicDipole<1.e-5,
            "Analytical response and energy/moment differences disagree.");

        // An active subset in reversed order must retain the original axes
        // and phases. Extrapolation can also be reconstructed externally.
        options.modes={2,0};
        options.extrapolate=options.numerical=false;
        const auto coarse=BuildAnharmonicField(spec,eq,modes,options);
        options.step*=.5;
        const auto fine=BuildAnharmonicField(spec,eq,modes,options);
        require(coarse.evaluations==8 && fine.evaluations==8 && fine.frequenciesCm[0]==modes.frequenciesCm[2] &&
            fine.quarticChangeCm==0. &&
            std::abs((4.*fine.quarticCm(1,1)-coarse.quarticCm(1,1))/3.-f.quarticCm(6,6))<1.e-9 &&
            ((4.*fine.dipole3.col(2)-coarse.dipole3.col(2))/3.-f.dipole3.col(20)).norm()<1.e-10,
            "Active-mode order, projected field or Richardson extrapolation.");
        std::atomic_bool stop{true};
        reject([&]{ BuildAnharmonicField(spec,eq,modes,options,&stop); });
        auto unstable=eq;
        unstable.gradient[0]=.1;
        reject([&]{ BuildAnharmonicField(spec,unstable,modes,options); });
        auto stale=modes;
        stale.massesU[1]*=2.;
        reject([&]{ BuildAnharmonicField(spec,eq,stale,options); });
        for (auto list:{std::vector<int>{-1},std::vector<int>{0,0},std::vector<int>{3}}) {
            options.modes=list;
            reject([&]{ BuildAnharmonicField(spec,eq,modes,options); });
        }
        options.modes.clear();
        for (double step:{0.,.001,.51,std::numeric_limits<double>::quiet_NaN()}) {
            options.step=step;
            reject([&]{ ValidateForceFieldOptions(options); });
        }
    }

    void chargedIsotopologue(const Chemistry::Basis& basis)
    {
        SurfaceSpec spec;
        std::istringstream input("2\nHD+\nH 0 0 3\nH 0 0 5\n");
        spec.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr,1,0);
        spec.restricted=spec.addAsymmetry=false;
        spec.initialGuess=0.;
        const auto optimized=OptimizeGeometry(spec);
        require(optimized.converged,"HD+ UHF minimum.");
        DerivativeRequest request;
        request.hessian=request.dipoleJacobian=DerivativeMethod::Numerical;
        const auto eq=Differentiate(spec,optimized.point,request);
        const auto mol=MoleculeAt(spec,eq.center);
        const auto modes=AnalyzeVibrations(mol,eq.hessian,eq.dipoleJacobian,Eigen::Vector2d(1.,2.));
        const auto f=BuildAnharmonicField(spec,eq,modes);
        // The extra response solve replaces the numerical center. Charge
        // +1 at the geometric midpoint gives a strictly linear moment in q.
        const double stretch=modes.cartesianModes(5,0)-modes.cartesianModes(2,0);
        const double omega=modes.frequenciesCm[0]/Spectral::wavenumberPerHartree;
        require(!f.numerical && f.evaluations==3 && std::abs(f.quarticCm(0,0))>1. &&
            std::abs(f.dipole1(2,0)+stretch/(6.*std::sqrt(omega)))<1.e-8 &&
            f.dipole2.norm()<1.e-8 && f.dipole3.norm()<1.e-8,
            "UHF isotope displacement, charge translation, or analytical response center.");
    }

    void correlatedField(const Chemistry::Basis& basis)
    {
        SurfaceSpec spec;
        std::istringstream input("2\nHeH+\nHe 0 0 0\nH 0 0 1.5\n");
        spec.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr,1,1);
        spec.method=PostHFMethod::MP2;
        spec.dipoleMethod=DipoleMethod::FiniteField;
        OptimizationOptions settings;
        settings.gradient=DerivativeMethod::Numerical;
        const auto optimized=OptimizeGeometry(spec,settings);
        require(optimized.converged,"HeH+ MP2 minimum.");
        DerivativeRequest request;
        request.gradient=request.hessian=request.dipoleJacobian=DerivativeMethod::Numerical;
        request.extrapolate=true;
        const auto eq=Differentiate(spec,optimized.point,request);
        const auto mol=MoleculeAt(spec,eq.center);
        const auto modes=AnalyzeVibrations(mol,eq.hessian,eq.dipoleJacobian);
        const auto f=BuildAnharmonicField(spec,eq,modes);
        require(f.numerical && f.evaluations==4 && f.field.evaluations==48 &&
            std::abs(f.cubicCm(0,0))>1. && std::abs(f.quarticCm(0,0))>1. &&
            f.dipole2.norm()>1.e-6 && f.dipole3.norm()>1.e-7,
            "Missing MP2 field terms or incorrect count of electric field probes.");
        // The moment at the origin participates in the even differences.
        // It must use exactly the same field model as the displaced points.
        spec.fieldStep*=.5;
        reject([&]{ BuildAnharmonicField(spec,eq,modes); });
        spec.dipoleMethod=DipoleMethod::RelaxedMP2;
        reject([&]{ BuildAnharmonicField(spec,eq,modes); });
    }
}

void runAnharmonicFieldTests(const std::filesystem::path& sto)
{
    Chemistry::Basis basis;
    basis.Load(sto.string());
    checkWater(basis);
    chargedIsotopologue(basis);
    correlatedField(basis);
}
