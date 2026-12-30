#include "CISGeometry.h"
#include "CITracking.h"
#include "HFDerivatives.h"
#include "MP2Dipole.h"
#include "Relativity.h"
#include "RestrictedHartreeFock.h"
#include <cmath>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    using Eigen::MatrixXd;
    using Eigen::VectorXd;

    void require(bool test,const char* message)
    {
        if (!test) throw std::runtime_error(message);
    }

    // Offset and tilt the bond. The d shell polarizes the occupied orbital,
    // and the s shell on the second atom has a different working and raw ID.
    Systems::Molecule model()
    {
        Systems::Molecule m;
        m.spherical=true;
        for (double exponent : {.76,.54}) {
            auto& atom=m.atoms.emplace_back(1);
            atom.AddShell("S");
            atom.shells.back().AddGaussians(exponent);
        }
        m.atoms[0].AddShell("D");
        m.atoms[0].shells.back().AddGaussians(.94);
        m.atoms[0].SetPosition({-.25,.13,-.41});
        m.atoms[1].SetPosition({.37,-.29,.83});
        m.Normalize();
        m.Init();
        return m;
    }

    void solve(RestrictedHartreeFock& hf,Systems::Molecule& m)
    {
        hf.normalIterAfterDIIS=0;
        hf.Init(&m);
        hf.Calculate();
        require(hf.converged,"Spherical derivative test did not converge");
    }

    void operators(const RestrictedHartreeFock& hf,const Systems::Molecule& m)
    {
        const MatrixXd t=m.CartesianTransform();
        auto raw=m;
        raw.spherical=false;
        require(t.rows()==8 && t.cols()==7,"Unexpected spherical derivative test basis");
        require(CICrossOverlap(m,m).isApprox(hf.GetOverlapMatrix().matrix,1.e-11),
                "Spherical cross overlap at the same geometry");
        auto shifted=raw;
        shifted.atoms[1].SetPosition({-.23,.48,.92});
        const MatrixXd cross=CICrossOverlap(raw,shifted);
        require(CICrossOverlap(m,shifted).isApprox(t.transpose()*cross,1.e-11) &&
                CICrossOverlap(shifted,m).isApprox(cross.transpose()*t,1.e-11),
                "Rectangular Cartesian and spherical cross overlap");
        shifted.spherical=true;
        require(CICrossOverlap(m,shifted).isApprox(t.transpose()*cross*t,1.e-11),
                "Spherical cross overlap at different geometries");
        const auto cart=CalculateSpinOrbitIntegrals(raw), pure=CalculateSpinOrbitIntegrals(m);
        for (int i=0;i<3;++i)
            require(pure.K[i].isApprox(t.transpose()*cart.K[i]*t,1.e-11),
                    "Spherical spin-orbit operator");

        // Rotation of the complete shell must leave both scalar operators invariant.
        const auto correction=CalculateScalarCorrection(hf);
        auto rotated=m;
        const auto bond=m.atoms[1].position-m.atoms[0].position;
        rotated.atoms[0].SetPosition({0.,0.,0.});
        rotated.atoms[1].SetPosition({0.,0.,bond.Length()});
        RestrictedHartreeFock other;
        solve(other,rotated);
        const auto reference=CalculateScalarCorrection(other);
        require(correction.massVelocity<0. && correction.darwin>0. &&
                std::abs(correction.massVelocity-reference.massVelocity)<1.e-11 &&
                std::abs(correction.darwin-reference.darwin)<1.e-11,
                "Rotation changed spherical scalar corrections");
    }
}

void RunSphericalDerivativeTests()
{
    auto m=model();
    RestrictedHartreeFock hf;
    solve(hf,m);
    operators(hf,m);
    const auto derivatives=AnalyticalHF(hf,true,true);
    const auto root=EvaluateCISGeometry(hf,1);
    const auto excited=AnalyticalCIS(hf,root);
    const auto correlated=AnalyticalMP2Dipole(hf);

    // Independently displace the second center. Test an entire Hessian and
    // dipole-Jacobian column as well as a tracked singlet energy derivative.
    auto displaced=[&](double dz) {
        auto moved=m;
        auto position=moved.atoms[1].position;
        position.Z+=dz;
        moved.atoms[1].SetPosition(position);
        RestrictedHartreeFock solver;
        solve(solver,moved);
        const auto tracked=EvaluateCISGeometry(solver,1,&root);
        require(tracked.overlap>.999,"Lost spherical CIS state on displacement");
        const auto moment=solver.GetMoment();
        VectorXd result(11);
        result << solver.GetTotalEnergy(), solver.GetTotalEnergy()+tracked.gapHartree,
            moment.X,moment.Y,moment.Z,AnalyticalHF(solver).gradient;
        return result;
    };
    constexpr double h=.0002;
    const VectorXd difference=(displaced(h)-displaced(-h))/(2*h);
    require(std::abs(difference[0]-derivatives.gradient[5])<2.e-6,
            "Spherical RHF gradient vs energy difference");
    require(std::abs(difference[1]-excited[5])<3.e-6,
            "Spherical CIS gradient vs tracked energy difference");
    require((difference.segment<3>(2)-derivatives.dipoleJacobian.col(5)).norm()<3.e-6,
            "Spherical RHF dipole Jacobian vs moment difference");
    require((difference.tail(6)-derivatives.hessian.col(5)).norm()<3.e-6,
            "Spherical RHF Hessian vs gradient difference");

    auto energy=[&](double field) {
        auto probe=m;
        probe.ElectricField={field,0.,0.};
        RestrictedHartreeFock solver;
        solve(solver,probe);
        return solver.GetTotalEnergy()+solver.CalculateMp2Energy()+solver.GetNuclearElectricFieldEnergy();
    };
    constexpr double f=.00002;
    require(std::abs(correlated[0]-(energy(-f)-energy(f))/(2*f))<2.e-6,
            "Spherical relaxed MP2 dipole vs finite-field energy derivative");
}
