#include "Basis.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include "SpinOrbitalCCSD.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <sstream>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    using GaussianIntegrals::IntegralsRepository;
    using Eigen::MatrixXd;
    using Systems::Molecule;

    void require(bool test, const char* message) {
        if (!test) throw std::runtime_error(message);
    }

    void shells() {
        Chemistry::Basis basis;
        std::istringstream input(
            "BASIS \"ao basis\" Spherical Print\nHe SP\n1 1 1\nHe D\n1 1\n"
            "He F\n1 1\nHe G\n1 1\nHe H\n1 1\nEND\n");
        basis.Load(input);
        require(basis.spherical,"Lost SPHERICAL directive");
        Molecule m;
        m.atoms=basis.atoms;
        m.Init();
        require(m.CartesianCount()==56 && m.CountNumberOfContractedGaussians()==56 &&
                m.CartesianTransform().isIdentity(),"Default Cartesian basis");
        m.spherical=true;
        const auto t=m.CartesianTransform();
        require(t.rows()==56 && t.cols()==36 && t.topLeftCorner(4,4).isIdentity(),"SP through H dimensions");
        IntegralsRepository repo(&m);
        Matrices::OverlapMatrix s(&repo);
        // All shells have one normalized primitive and different angular ranks.
        // Orthogonality to every lower rank detects unwanted trace components.
        require(s.matrix.isIdentity(1.e-12),"Real solid harmonic normalization or trace");
        require(t(9,6)==1. && t(4,6)==-.5 && t(7,6)==-.5 &&
                t(5,4)==1. && t(8,5)==1. && t(6,7)==1., "Real d ordering/phase");
        auto broken=m;
        broken.atoms[0].shells.back().basisFunctions.pop_back();
        try { (void)broken.CartesianTransform(); }
        catch (const std::invalid_argument&) {
            std::istringstream replacement("BASIS Cartesian\nHe S\n1 1\nEND\n");
            basis.Load(replacement);
            require(!basis.spherical,"Stale SPHERICAL directive on reload");
            return;
        }
        throw std::runtime_error("Incomplete pure shell was accepted");
    }

    Molecule pair() {
        Chemistry::Basis basis;
        std::istringstream input(
            "H S\n1.2 1\nH D\n1.1 .75\n.4 .3\nH F\n.7 1\n");
        basis.Load(input);
        Molecule m;
        m.atoms=basis.atoms;
        auto& second=m.atoms.emplace_back(1);
        second.AddShell("SP");
        second.shells.back().AddGaussians(.65);
        second.SetPosition({.6,-.8,1.});
        // Unusual storage order tests canonical Cartesian index handling.
        auto& d=m.atoms[0].shells[1].basisFunctions;
        std::reverse(d.begin(),d.end());
        m.Normalize();
        m.Init();
        return m;
    }

    void integrals() {
        auto cart=pair(),pure=cart;
        pure.spherical=true;
        const auto t=pure.CartesianTransform();
        IntegralsRepository a(&cart),b(&pure);
        a.CalculateElectronElectronIntegrals();
        b.CalculateElectronElectronIntegrals();
        const auto raw=a.GetSpatialIntegrals(), projected=b.GetSpatialIntegrals();
        // Compare every working quartet with an independent, dense transform
        // of the scalar Cartesian path. Also check the shared packed table.
        IntegralsRepository shared;
        shared.ShareElectronElectronIntegrals(b);
        const int n=int(t.rows()), m=int(t.cols());
        MatrixXd eris(n*n,n*n), transform(n*n,m*m);
        for (int i=0;i<n;++i) for(int j=0;j<n;++j) {
            for(int k=0;k<n;++k) for(int l=0;l<n;++l)
                eris(n*i+j,n*k+l)=raw(i,j,k,l);
            for(int k=0;k<m;++k) for(int l=0;l<m;++l)
                transform(n*i+j,m*k+l)=t(i,k)*t(j,l);
        }
        const MatrixXd expected=transform.transpose()*eris*transform;
        for(int i=0;i<m;++i) for(int j=0;j<m;++j)
            for(int k=0;k<m;++k) for(int l=0;l<m;++l)
                require(std::abs(expected(m*i+j,m*k+l)-projected(i,j,k,l))<2.e-11 &&
                        projected(i,j,k,l)==shared.getElectronElectron(l,k,j,i),
                        "Spherical repulsion quartet or packed symmetry");
        const auto check=[&](const auto& x,const auto& y) {
            require(y.isApprox(t.transpose()*x*t,1.e-12),"One-electron transformation");
        };
        // Cover both an empty one-electron cache and a dipole-only cache.
        const Matrices::MomentMatrix y(&b);
        check(Matrices::KineticMatrix(&a).matrix,Matrices::KineticMatrix(&b).matrix);
        check(Matrices::NuclearMatrix(&a).matrix,Matrices::NuclearMatrix(&b).matrix);
        const Matrices::MomentMatrix x(&a);
        check(x.matrix,y.matrix);
        check(x.matrixY,y.matrixY);
        check(x.matrixZ,y.matrixZ);
    }

    Eigen::Vector3d solve(Molecule& m,bool orthogonal) {
        RestrictedHartreeFock rhf;
        rhf.useOrthonormalBasis=orthogonal;
        rhf.normalIterAfterDIIS=0;
        rhf.Init(&m);
        rhf.Calculate();
        require(rhf.converged && rhf.numberOfOrbitals==17 &&
                std::abs(rhf.CalculateAtomicCharge(0)+rhf.CalculateAtomicCharge(1))<1.e-10,
                "Spherical RHF charges");
        SpinOrbitalCCSD cc(rhf);
        const double energy=cc.solve();
        require(std::abs(cc.triplesCorrection())<1.e-13,"Two-electron triples");
        return {rhf.GetTotalEnergy(),rhf.CalculateMp2Energy(),energy};
    }

    // Independent PySCF references from tests/derivative_reference.py,
    // using the repository's aug-cc-pVDZ basis and a 1.75 bohr H-F bond.
    void hydrogenFluoride(const std::filesystem::path& directory) {
        Chemistry::Basis basis;
        basis.Load((directory / "aug-cc-pvdz.1.nw").string());
        require(basis.spherical && basis.Supports(1,9),"Expected spherical aug-cc-pVDZ for H and F");
        Molecule m;
        m.atoms={*basis.FindAtomByZ(1),*basis.FindAtomByZ(9)};
        m.atoms[1].SetPosition({0.,0.,1.75});
        m.alphaElectrons=m.betaElectrons=5;
        auto check=[&](bool spherical,int count,double energy,double correlation) {
            m.spherical=spherical;
            m.Init();
            require(m.CountNumberOfContractedGaussians()==count,"H-F aug-cc-pVDZ AO count");
            struct Probe : RestrictedHartreeFock {
                bool hasFockRows() const { return bool(fockRows); }
            } hf;
            hf.integralsRepository.SetUseLotsOfMemory(false);
            hf.UseDIIS=true;
            hf.normalIterAfterDIIS=0;
            hf.Init(&m);
            const double direct=hf.Calculate();
            require(hf.converged && !hf.hasFockRows(),"Expected direct H-F RHF in low-memory mode");
            // Restart from the initial guess, reusing the same AO integrals.
            hf.integralsRepository.SetUseLotsOfMemory(true);
            const double packed=hf.Calculate();
            require(hf.converged && hf.hasFockRows() && std::abs(direct-packed)<1.e-9,
                    "Packed H-F RHF is unavailable or disagrees with direct contraction");
            require(std::abs(packed-energy)<1.e-8,
                    "H-F RHF energy differs from PySCF");
            require(std::abs(hf.CalculateMp2Energy()-correlation)<1.e-7,
                    "H-F MP2 correlation differs from PySCF");
        };
        check(basis.spherical,32,-100.03300532114476,-.22508702880901);
        check(false,34,-100.03394784565378,-.23181724604018);
    }

    void rotations() {
        auto m=pair();
        m.spherical=true;
        const auto ref=solve(m,false);
        m.atoms[1].SetPosition({0.,0.,std::sqrt(2.)});
        require((ref-solve(m,true)).norm()<1.e-8,"Rigid rotation changed spherical RHF, MP2 or CCSD(T)");
        m.betaElectrons=0;
        UnrestrictedHartreeFock uhf;
        uhf.Init(&m);
        uhf.Calculate();
        require(uhf.converged && std::abs(uhf.CalculateAtomicCharge(0)+uhf.CalculateAtomicCharge(1)-1.)<1.e-9,
                "Spherical UHF charge");
        m.atoms.resize(1);
        m.Init();
        uhf.enforceAtomicSymmetry=true;
        uhf.UseDIIS=true;
        uhf.Init(&m);
        uhf.Calculate();
        require(uhf.AtomicSymmetryActive() && uhf.converged,"Pure atomic reflections");
    }
}

void RunSphericalTests(const std::filesystem::path& directory) {
    shells();
    integrals();
    rotations();
    hydrogenFluoride(directory);
}
