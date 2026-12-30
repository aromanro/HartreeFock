#include "MP2Dipole.h"
#include "MP2DipoleDetail.h"
#include "EnergySurface.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <type_traits>

namespace {
    using namespace HartreeFock;

    void openShellJacobian(const Systems::Molecule& ion)
    {
        SurfaceSpec s;
        s.molecule=ion;
        s.method=PostHFMethod::MP2;
        s.restricted=false;
        s.useOrthonormalBasis=true;
        s.dipoleMethod=DipoleMethod::RelaxedMP2;
        DerivativeRequest r;
        r.gradient=DerivativeMethod::None;
        r.dipoleJacobian=DerivativeMethod::Numerical;
        r.extrapolate=true;
        const auto x=CoordinatesBohr(ion);
        const auto relaxed=Differentiate(s,x,r);
        const auto& d=relaxed.dipoleJacobian;
        // Moving all three atoms together changes the moment by the
        // displacement times the net charge (+1 for this water cation).
        if (!(d.leftCols(3)+d.middleCols(3,3)+d.rightCols(3)).isIdentity(2.e-6))
            throw std::runtime_error("UHF MP2 dipole Jacobian violates the charge sum rule");

        // Independently differentiate field energies for one off-axis
        // displacement, including the occupied-space seed in Cholesky SCF.
        s.dipoleMethod=DipoleMethod::FiniteField;
        auto probe=[&](double h) {
            Eigen::VectorXd moved=x;
            moved[1]+=h;
            return EvaluateSurface(s,moved).dipole;
        };
        const double h=.0025;
        const Eigen::Vector3d derivative=(probe(h)-probe(-h))/(2.*h);
        if (!((derivative-d.col(1)).norm()<3.e-5))
            throw std::runtime_error("Open-shell MP2 dipole Jacobian disagrees with field derivatives");
    }

    template<class HF>
    void compareFields(Systems::Molecule mol,bool cholesky)
    {
        HF hf;
        hf.normalIterAfterDIIS=0;
        hf.useOrthonormalBasis=cholesky;
        hf.Init(&mol);
        hf.Calculate();
        if (!hf.converged) throw std::runtime_error("MP2 dipole reference failed");
        const auto reference=hf.GetMoment();
        const auto mu=AnalyticalMP2Dipole(hf);
        const Eigen::Vector3d muHF(reference.X,reference.Y,reference.Z);
        if (!((mu-muHF).norm()>1.e-5 && hf.GetMP2Energy()<0.))
            throw std::runtime_error("Missing MP2 correlation correction to permanent dipole");
        if constexpr (std::is_same_v<HF,RestrictedHartreeFock>) {
            // These small references use the spin-orbital algorithm above.
            // Repeat with the closed-shell contraction and its own A+B.
            const double energy=hf.GetMP2Energy();
            const auto selective=MP2DipoleDetail::selectiveDipole(hf);
            if (!((selective-mu).norm()<1.e-10 && std::abs(hf.GetMP2Energy()-energy)<1.e-11))
                throw std::runtime_error("Selective RHF MP2 dipole or energy disagrees with spin orbitals");
        }

        // Independently reoptimize every field point and difference the
        // total MP2 energy, including the nuclear coupling to the field.
        auto energy=[&](int axis,double field) {
            auto displaced=mol;
            displaced.ElectricField={axis==0 ? field : 0.,axis==1 ? field : 0.,axis==2 ? field : 0.};
            HF solver;
            solver.normalIterAfterDIIS=0;
            solver.Init(&displaced);
            return solver.CalculateWithOptionalMp2(true)+solver.GetNuclearElectricFieldEnergy();
        };
        const double step=2.e-5;
        Eigen::Vector3d numerical;
        for (int d=0;d<3;++d)
            numerical[d]=(energy(d,-step)-energy(d,step))/(2.*step);
        const double error=(mu-numerical).norm();
        std::cout << "Relaxed MP2 dipole vs finite fields " << error << '\n';
        if (!(error<2.e-6)) throw std::runtime_error("Analytical MP2 dipole vs energy derivatives");

        // The extra correlated density has zero charge. Only the net
        // molecular charge contributes to the change under translation.
        const Vector3D<double> shift(.15,-.26,.33);
        int charge=-int(mol.ElectronsNumber());
        for (auto& atom:mol.atoms) {
            charge+=atom.Z;
            atom.SetPosition(atom.position+shift);
        }
        hf.Init(&mol);
        hf.Calculate();
        const auto translated=AnalyticalMP2Dipole(hf);
        if (!((translated-mu-charge*Eigen::Vector3d(shift.X,shift.Y,shift.Z)).norm()<1.e-7))
            throw std::runtime_error("Translated MP2 dipole has wrong origin dependence");

        hf.converged=false;
        try { AnalyticalMP2Dipole(hf); }
        catch (const std::invalid_argument&) { return; }
        throw std::runtime_error("MP2 dipole accepted an unconverged reference");
    }
}

void runMP2DipoleTests(const std::filesystem::path& sto)
{
    Chemistry::Basis basis;
    basis.Load(sto.string());
    Systems::Molecule lih;
    lih.atoms={*basis.FindAtomByZ(3),*basis.FindAtomByZ(1)};
    lih.atoms[1].SetPosition({.72,-1.28,2.61});
    lih.Init();
    compareFields<RestrictedHartreeFock>(lih,true);

    Systems::Molecule ion;
    ion.atoms={*basis.FindAtomByZ(1),*basis.FindAtomByZ(1),*basis.FindAtomByZ(8)};
    ion.atoms[0].SetPosition({.15,1.33,-1.23});
    ion.atoms[1].SetPosition({.24,-1.5,-1.1});
    auto neutral=ion;
    neutral.Init();
    compareFields<RestrictedHartreeFock>(neutral,false);
    ion.alphaElectrons=5;
    ion.betaElectrons=4;
    ion.Init();
    compareFields<UnrestrictedHartreeFock>(ion,false);
    openShellJacobian(ion);
}
