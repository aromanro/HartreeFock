#include "DipoleResponse.h"
#include "DirectTDHF.h"
#include "Basis.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include "PostHF.h"
#include <filesystem>
#include <iostream>
#include <limits>
#include <sstream>

namespace {
    using namespace Spectral;

    void require(bool condition, const char* message)
    {
        if (!condition) throw std::runtime_error(message);
    }

    template<class Exception, class F>
    void rejects(F operation, const char* message)
    {
        try { operation(); }
        catch (const Exception&) { return; }
        throw std::runtime_error(message);
    }

    void sumRules()
    {
        ElectronicSpectrum spectrum;
        spectrum.transitions.push_back({.5, {1.,-2.,0.}});
        const DipoleSum sum(spectrum);
        Eigen::Matrix3d expected;
        expected << 4.,-8.,0., -8.,16.,0., 0.,0.,0.;
        const auto result = sum.evaluate();
        require((result.alpha - expected).norm() < 1.e-13 &&
            std::abs(result.isotropic() - 20./3.) < 1.e-13, "Static polarizability tensor");
        require((sum.evaluate(.25).alpha - expected*(4./3.)).norm() < 1.e-13 &&
            sum.evaluate(.75).isotropic().real() < 0., "Dispersive polarizability");
        rejects<std::domain_error>([&]{sum.evaluate(.5);}, "Undamped pole accepted");
        rejects<std::invalid_argument>([&]{sum.evaluate(-.1);}, "Negative frequency accepted");
        std::atomic_bool cancel{true};
        rejects<std::runtime_error>([&]{sum.evaluate(0., 0., &cancel);}, "Cancellation ignored");
        spectrum.transitions[0].reverseTransitionDipole.emplace(2.,0.,1.);
        spectrum.transitions.push_back({.25, {1.,0.,0.}, 0, 2, Vector3D<double>(-1.,0.,0.)});
        spectrum.transitions.push_back({.25, {1.,0.,0.}, 0, 3, Vector3D<double>(-1.e-10,0.,0.)});
        spectrum.transitions.push_back({.25, {0.,0.,0.}});
        const DipoleSum eom(spectrum);
        const auto alpha = eom.evaluate().alpha;
        require(eom.negativeCount() == 1 && alpha(0,0) == 8. && alpha(0,1) == -8. &&
            alpha(1,0) == -8. && alpha(1,2) == -4. && eom.evaluate(.25).alpha.allFinite(),
            "Symmetrized two-moment response or dark and negative lines");
        spectrum.transitions[0].transitionDipole.X = std::numeric_limits<double>::infinity();
        rejects<std::invalid_argument>([&]{DipoleSum invalid(spectrum);}, "Nonfinite moment accepted");
        spectrum.transitions={{.3,{1.,1.,1.},0,1,Vector3D<double>(1.,5.,-6.)}};
        const auto orthogonal=DipoleSum(spectrum).evaluate(.3,.05);
        require(orthogonal.alpha(2,2).imag()<0. && orthogonal.crossSectionMb()>=0. &&
            orthogonal.crossSectionMb()<1.e-13,"Roundoff from a traceless EOM residue");
    }
    void damping()
    {
        ElectronicSpectrum spectrum;
        spectrum.transitions.push_back({.5, {1.,-2.,0.}});
        const DipoleSum sum(spectrum);
        const auto p = sum.evaluate(.5,.1);
        // At resonance: 1/(-i gamma) + 1/(2 gap + i gamma).
        const std::complex<double> pole(1./1.01, 10. - .1/1.01);
        require(std::abs(p.alpha(0,0)-pole)<1.e-12 && std::abs(p.alpha(0,1)+2.*pole)<1.e-12 &&
            std::abs(p.isotropic()-5.*pole/3.)<1.e-12, "Complex resonant response");
        require(std::abs(p.crossSectionMb() - 4.*M_PI/137.035999177 * .5 * 5./3. *
            pole.imag() * 28.002852) < 1.e-5, "Absolute cross section in megabarns");
        require(sum.evaluate(0.,.1).crossSectionMb()==0. && sum.evaluate(.2).crossSectionMb()==0.,
            "Spurious DC or undamped absorption");
        rejects<std::invalid_argument>([&]{sum.evaluate(.2,-.01);}, "Negative damping accepted");
        rejects<std::invalid_argument>([&]{sum.evaluate(.2,std::numeric_limits<double>::quiet_NaN());},
            "NaN damping accepted");
        // For an isolated pole the integral of sigma over positive photon
        // energies (hartree) is 2 pi^2 f / c, independent of the width.
        double area=0.;
        for (int i=0;i<20000;++i) area+=sum.evaluate((i+.5)*.001,.01).crossSectionMb()*.001;
        require(std::abs(area/(2.*M_PI*M_PI*28.002852/137.035999177) -
            spectrum.transitions.front().getOscillatorStrength()) < .0012, "Integrated absorption strength");
    }

    void scans()
    {
        ElectronicSpectrum spectrum;
        spectrum.transitions.push_back({.5, {1.,-2.,0.}});
        const DipoleSum sum(spectrum);
        DipoleGrid grid{SpectrumUnit::Nanometer,100.,200.,3,.2};
        const auto scan=DipoleScan::calculate(grid,sum);
        require(scan.samples.size()==3 && scan.samples[0].energyHartree>scan.samples[2].energyHartree &&
            (scan.samples[1].alpha-sum.evaluate(wavelengthNmHartree/150.,.2/Hartree).alpha).norm()<1.e-12,
            "Wavelength grid");
        std::ostringstream csv;
        scan.writeCSV(csv);
        const auto text=csv.str();
        std::size_t done=0;
        const auto parallel=DipoleScan::calculate(grid,sum,nullptr,2,
            [&](const std::string&,std::size_t completed,std::size_t total) {
                require(completed>=done && completed<=total && total==3,"Frequency progress");
                done=completed;
            });
        std::ostringstream ordered;
        parallel.writeCSV(ordered);
        require(done==3 && text==ordered.str(),"Parallel frequency scan changed results");
        std::atomic_bool cancel{false};
        rejects<std::runtime_error>([&] {
            DipoleScan::calculate(grid,sum,&cancel,2,
                [&](const std::string&,std::size_t,std::size_t) { cancel=true; });
        },"Frequency scan ignored cancellation");
        std::ostringstream fixed;
        fixed << std::fixed;
        scan.writeCSV(fixed);
        require(text==fixed.str(),"CSV precision depends on the caller's stream format");
        std::ostringstream labeled;
        scan.writeCSV(labeled,"CASCI(2,2) \"limited\"");
        require(labeled.str().find(",calculation\n")!=std::string::npos &&
            labeled.str().find(",\"CASCI(2,2) \"\"limited\"\"\"\n")!=std::string::npos,
            "CSV provenance quoting");
        require(text.find("Re_xy_au,Im_xy_au")!=std::string::npos && text.find("static,0,eV,0,0,")!=std::string::npos &&
            text.find("scan,150,nm,")!=std::string::npos && std::count(text.begin(),text.end(),'\n')==5,
            "Tensor CSV");
        grid.first=0.;
        rejects<std::invalid_argument>([&]{grid.validate();},"Zero wavelength accepted");
        grid.unit=SpectrumUnit::Terahertz;
        const auto thz=DipoleScan::calculate(grid,sum);
        require(thz.samples.front().alpha(0,0).real()<thz.staticResponse.alpha(0,0).real() &&
            thz.staticResponse.alpha(0,0).real()==4. && std::abs(thz.samples[1].energyHartree*Hartree-.41356677)<1.e-7,
            "Static response and damped frequency scan");
        grid.count=1;
        rejects<std::invalid_argument>([&]{grid.validate();},"Unequal single point bounds accepted");
        grid.last=0.;
        grid.dampingEV=0.;
        require(DipoleScan::calculate(grid,sum).samples.front().alpha(0,0)==4., "Static point");
        grid.count=100002;
        rejects<std::invalid_argument>([&]{grid.validate();},"Excessive scan count accepted");

        // The first and last intervals are distinct in all three cases.
        // Interior samples can collapse on the axis or in conversion to hartree.
        for (auto narrow : {DipoleGrid{SpectrumUnit::ElectronVolt,1.,1.0000000000000004,4,.1},
                DipoleGrid{SpectrumUnit::ElectronVolt,1.8,1.8000000000000007,4,.1},
                DipoleGrid{SpectrumUnit::Nanometer,1.2000000000000002,1.2000000000000013,6,.1}})
            rejects<std::invalid_argument>([&]{narrow.validate();},"Repeated interior frequency accepted");
        DipoleGrid{SpectrumUnit::ElectronVolt,1.,1.0000000000000004,2,.1}.validate();
    }

    void directChecks()
    {
        const Eigen::MatrixXd a = Eigen::MatrixXd::Constant(1,1,.625);
        const Eigen::MatrixXd b = Eigen::MatrixXd::Constant(1,1,.375);
        const Eigen::MatrixXd d = Eigen::RowVector3d(1.,-2.,3.);
        const DirectTDHF solver(a,b,d);
        const std::complex<double> z(.41,.002);
        const auto tensor = solver.evaluate(z.real(),z.imag()).alpha;
        require((tensor - (.5/(.25-z*z))*(d.transpose()*d)).norm()<1.e-11, "Driven one-mode response");
        rejects<std::runtime_error>([&]{DirectTDHF invalid(b,a,d);}, "Unstable A-B accepted");
        rejects<std::runtime_error>([&]{DirectTDHF invalid(b,-a,d);}, "Unstable A+B accepted");
        rejects<std::domain_error>([&]{solver.evaluate(.5);}, "Singular direct solve accepted");
        std::atomic_bool stop{true};
        rejects<std::runtime_error>([&]{solver.evaluate(.5,.1,&stop);}, "Direct cancellation ignored");
        require(DirectTDHF({}, {}, Eigen::MatrixXd(0,3)).evaluate().alpha.isZero(), "Empty response space");
        // A zero leading pivot in the shifted system is not a pole.
        // A-B = I and (A+B)-I has only off-diagonal entries.
        Eigen::Matrix2d coupled;
        coupled << 1.,.125,.125,1.;
        const Eigen::MatrixXd rhs=Eigen::MatrixXd::Identity(2,3);
        const auto pivot=DirectTDHF(coupled,coupled-Eigen::Matrix2d::Identity(),rhs).evaluate(1.);
        require(std::abs(pivot.alpha(0,1)-8.)<1.e-12 && std::abs(pivot.alpha(0,0))<1.e-12,
            "Nonsingular zero pivot rejected");
        // A resonance with little weight in the last row can have all QR
        // pivots above the roundoff threshold despite a singular shifted H.
        coupled << 1.000001,.001,.001,2.;
        const auto id=Eigen::Matrix2d::Identity();
        Eigen::MatrixXd driving=Eigen::MatrixXd::Zero(2,3);
        driving(0,0)=1.;
        const DirectTDHF resonance((coupled+id)*.5,(coupled-id)*.5,driving);
        rejects<std::domain_error>([&]{resonance.evaluate(1.);},"Missed coupled TDHF pole");
        require(resonance.evaluate(1.,.001).alpha(0,0).imag()>990. &&
            resonance.evaluate(.999).alpha(0,0).real()>990., "Spurious pole near resonance");
        coupled.setZero();
        coupled.diagonal()<<2.,1.;
        require(std::abs(DirectTDHF(coupled,Eigen::Matrix2d::Zero(),driving).evaluate(1.).alpha(0,0)-4./3.)<1.e-12,
            "Spurious pole in unforced block");
        // Rotate the dark and bright excitations into the same tridiagonal
        // block. Only the symmetric mode at 2 has a nonzero dipole.
        coupled << 1.5,.5,.5,1.5;
        driving(1,0)=1.;
        const DirectTDHF rotated(coupled,Eigen::Matrix2d::Zero(),driving);
        require(std::abs(rotated.evaluate(1.).alpha(0,0)-8./3.)<1.e-12,
            "Spurious pole in a rotated dark mode");
        rejects<std::domain_error>([&]{rotated.evaluate(2.);},"Missed bright mode after rotation");
        driving(1,1)=1.e-16;
        const DirectTDHF weak(coupled,Eigen::Matrix2d::Zero(),driving);
        rejects<std::domain_error>([&]{weak.evaluate(1.);},"An independent weak polarization was discarded");
        rejects<std::invalid_argument>([&]{DirectTDHF invalid(a,b,Eigen::MatrixXd::Zero(3,1));},
            "Incorrect dipole dimensions accepted");
    }

    template<class HF>
    void compare(Systems::Molecule molecule, const char* name, bool checkField)
    {
        molecule.Init();
        HF hf;
        hf.normalIterAfterDIIS=0;
        hf.Init(&molecule);
        hf.Calculate();
        require(hf.converged,"Polarizability reference failed to converge");
        const auto spectrum=HartreeFock::PostHFSpectrum(hf,HartreeFock::PostHFMethod::TDHF,{});
        require(!spectrum.transitions.empty(),"Empty TDHF state sum");
        const DipoleSum sum(spectrum);
        const DirectTDHF direct(hf);
        double error=0.;
        for (const auto& z : {std::complex<double>(0.,0.), {.1,0.}, {.2,.001}, {.8,.03},
                {spectrum.transitions.front().energy,.005}}) {
            const auto one=sum.evaluate(z.real(),z.imag());
            const auto two=direct.evaluate(z.real(),z.imag());
            const double delta=(one.alpha-two.alpha).norm()/(1.+one.alpha.norm());
            require(delta<1.e-8 && std::abs(one.crossSectionMb()-two.crossSectionMb()) <
                1.e-7*(1.+std::abs(one.crossSectionMb())), "Direct response vs full TDHF sum");
            error=(std::max)(error,delta);
        }
        const auto response=direct.evaluate();
        std::cout << name << " static isotropic alpha " << response.isotropic().real()
                  << ", maximum scaled tensor difference " << error << std::endl;
        if (!checkField) {
            const auto one=HartreeFock::PostHFSpectrum(hf,HartreeFock::PostHFMethod::TDHF,
                {1,0.,CISAlgorithm::Davidson});
            require(one.transitions.size()==1 && one.transitions.front().upperState==3 &&
                std::abs(one.transitions.front().energy-spectrum.transitions.front().energy)<1.e-9,
                "Davidson and dense UTDHF disagree after two dark atomic modes");
            return;
        }
        auto moment=[&](int axis,double strength) {
            auto probe=molecule;
            probe.ElectricField={axis==0?strength:0.,axis==1?strength:0.,axis==2?strength:0.};
            HF field;
            field.normalIterAfterDIIS=0;
            field.Init(&probe);
            field.Calculate();
            require(field.converged,"Finite-field reference failed");
            auto m=field.GetMoment();
            return Eigen::Vector3d(m.X,m.Y,m.Z);
        };
        Eigen::Matrix3d derivative;
        constexpr double h=1.e-4;
        for (int j=0;j<3;++j) derivative.col(j)=(moment(j,h)-moment(j,-h))/(2.*h);
        const double difference=(response.alpha.real()-derivative).norm();
        std::cout << name << " static tensor vs finite field " << difference << std::endl;
        require(difference<2.e-5,"Static polarizability disagrees with finite fields");
    }
}

void runDipoleResponseTests(const std::filesystem::path& sto)
{
    sumRules();
    damping();
    directChecks();
    scans();
    Chemistry::Basis basis;
    basis.Load(sto.string());
    require(basis.FindAtomByZ(1) && basis.FindAtomByZ(5) && basis.FindAtomByZ(8),
        "Polarizability tests require a readable STO-3G basis with H, B and O.");
    Systems::Molecule water;
    water.atoms={*basis.FindAtomByZ(1),*basis.FindAtomByZ(1),*basis.FindAtomByZ(8)};
    water.atoms[0].SetPosition({.15,1.33,-1.23});
    water.atoms[1].SetPosition({.24,-1.5,-1.1});
    water.alphaElectrons=water.betaElectrons=5;
    compare<HartreeFock::RestrictedHartreeFock>(water,"Water RHF",true);
    water.betaElectrons=4;
    compare<HartreeFock::UnrestrictedHartreeFock>(water,"Water ion UHF",true);
    Systems::Molecule boron;
    boron.atoms={*basis.FindAtomByZ(5)};
    boron.alphaElectrons=3;
    boron.betaElectrons=2;
    compare<HartreeFock::UnrestrictedHartreeFock>(boron,"Boron UHF (dark zero modes)",false);
    // Both signs of the SCF splitting of the two dark p-shell rotations.
    for (const char* file : {"6-31g.1.nw","6-311g.0.nw"}) {
        Chemistry::Basis split;
        split.Load((sto.parent_path()/file).string());
        for (int z : {5,6}) {
            const auto* atom=split.FindAtomByZ(z);
            require(atom!=nullptr,"Missing split-valence B or C basis");
            Systems::Molecule open;
            open.atoms={*atom};
            open.alphaElectrons=z-2;
            open.betaElectrons=2;
            compare<HartreeFock::UnrestrictedHartreeFock>(open,z==5?"Boron UHF":"Carbon UHF",false);
        }
    }
    // Test the wide energy range of the dedicated atomic hydrogen basis.
    // Forming a squared-frequency matrix loses the spherical symmetry here.
    Chemistry::Basis extended;
    extended.Load((sto.parent_path()/"hydrogen-et.nw").string());
    require(extended.FindAtomByZ(1)!=nullptr,"Missing hydrogen-et.nw next to the STO-3G basis.");
    Systems::Molecule hydrogen;
    hydrogen.atoms={*extended.FindAtomByZ(1)};
    hydrogen.alphaElectrons=1;
    hydrogen.betaElectrons=0;
    hydrogen.Init();
    HartreeFock::UnrestrictedHartreeFock atom;
    atom.enforceAtomicSymmetry=true;
    atom.addAsymmetry=false;
    atom.alpha=.5;
    atom.initGuess=0.;
    atom.normalIterAfterDIIS=0;
    atom.integralsRepository.SetUseLotsOfMemory(true);
    atom.Init(&hydrogen);
    atom.Calculate();
    const DirectTDHF direct(atom);
    const auto alpha=direct.evaluate();
    const auto dynamic=direct.evaluate(10./Hartree,.1/Hartree);
    const auto ucis=HartreeFock::PostHFSpectrum(atom,HartreeFock::PostHFMethod::CIS,{});
    const DipoleSum sum(ucis);
    require((alpha.alpha-4.497605303*Eigen::Matrix3d::Identity()).norm()<1.e-7 &&
        (dynamic.alpha-sum.evaluate(10./Hartree,.1/Hartree).alpha).norm()<1.e-6,
        "Hydrogen static isotropy or near-resonance response vs one-electron CIS");
    std::cout << "Dipole polarizability tests passed\n";
}
