#include "Vibrations.h"
#include "VibrationalSolverPolicy.h"
#include "RadialDVR.h"
#include "EnergySurface.h"
#include "RestrictedHartreeFock.h"
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    using Eigen::MatrixXd;
    using Eigen::VectorXd;

    void require(bool test, const char* message)
    {
        if (!test) throw std::runtime_error(message);
    }

    template<class F> void mustReject(F f, const char* message)
    {
        try { f(); }
        catch (const std::exception&) { return; }
        throw std::runtime_error(message);
    }

    // Independent radial finite differences give the complete internal
    // Hessian of a diatomic after translations and rotations are removed.
    NormalModes radialFixture(const Chemistry::Basis& basis, unsigned z, double r)
    {
        Systems::Molecule mol;
        mol.atoms = { *basis.FindAtomByZ(z), *basis.FindAtomByZ(1) };
        mol.Init();
        const auto solve = [&](double distance) {
            mol.atoms[1].SetPosition({ 0., 0., distance });
            RestrictedHartreeFock hf;
            hf.Init(&mol);
            const double energy = hf.Calculate();
            require(hf.converged, "RHF for diatomic normal mode test");
            return std::make_pair(energy,hf.GetMoment().Z);
        };
        const double step = .001;
        const auto plus = solve(r+step), minus = solve(r-step), center = solve(r);
        const double forceConstant = (plus.first - 2.*center.first + minus.first) / (step*step);
        const double dipole = (plus.second - minus.second) / (2.*step);
        VectorXd axis = VectorXd::Zero(6);
        axis[2] = -1.;
        axis[5] = 1.;
        const MatrixXd H = forceConstant * axis * axis.transpose();
        MatrixXd D = MatrixXd::Zero(3,6);
        D.row(2) = dipole * axis.transpose();
        const auto m = AnalyzeVibrations(mol,H,D);
        require(m.rigidRank == 5 && m.rotor == Rotor::Linear && m.modes.cols() == 1 &&
            m.imaginary == 0 && m.marginal == 0 && m.frequenciesCm[0] > 0. &&
            m.rotationalCm[0] == 0. && m.rotationalCm[1] == m.rotationalCm[2],
            "Diatomic Eckart projection");
        const auto doubled = AnalyzeVibrations(mol,H,D,2.*m.massesU);
        require(std::abs(m.frequenciesCm[0] / doubled.frequenciesCm[0] - std::sqrt(2.)) < 1.e-12 &&
            (m.rotationalCm - 2.*doubled.rotationalCm).norm() < 1.e-10 &&
            std::abs(m.intensities[0] - 2.*doubled.intensities[0]) < 1.e-12,
            "Isotope scaling at fixed curvature");
        const auto saddle = AnalyzeVibrations(mol,-H);
        require(saddle.imaginary == 1 && saddle.frequenciesCm[0] < 0. && saddle.zpeHartree == 0.,
            "Saddle lost its imaginary mode");
        mustReject([&] { AnalyzeVibrations(mol,H,D,VectorXd::Zero(2)); }, "Accepted invalid masses");
        return m;
    }

    void modeCounts()
    {
        Systems::Molecule mol;
        mol.atoms.emplace_back(8);
        require(AnalyzeVibrations(mol, MatrixXd::Zero(3,3)).modes.cols() == 0, "Atomic internal modes");
        mol.atoms.emplace_back(1);
        mol.atoms.emplace_back(1);
        mol.atoms[1].SetPosition({1.5, 1., 0.});
        mol.atoms[2].SetPosition({-1.5, 1., 0.});
        const auto H = MatrixXd::Identity(9,9);
        const auto water = AnalyzeVibrations(mol,H);
        require(water.rotor == Rotor::Asymmetric && water.rigidRank == 6 &&
            water.modes.cols() == 3 && (water.modes.transpose() * water.modes -
                MatrixXd::Identity(3,3)).norm() < 1.e-12, "Bent water internal modes");
        mol.atoms[0].Z = 6;
        mol.atoms[1].Z = mol.atoms[2].Z = 8;
        mol.atoms[1].SetPosition({ 2.,0.,0. });
        mol.atoms[2].SetPosition({ -2.,0.,0. });
        const auto co2 = AnalyzeVibrations(mol,H);
        require(co2.rotor == Rotor::Linear && co2.modes.cols() == 4 &&
            std::abs(co2.frequenciesCm[1] - co2.frequenciesCm[2]) < 1.e-9, "CO2 bending degeneracy");
        mol.atoms[0].SetPosition({0., 8.e-4, 0.});
        require(AnalyzeVibrations(mol,H).borderlineLinear, "Nearly linear molecule warning");

        // A tilted HCN saved to four decimal places should keep both bends.
        mol.atoms[1].Z = 1;
        mol.atoms[2].Z = 7;
        mol.atoms[0].SetPosition({0.,0.,0.});
        const auto place=[&](bool rounded) {
            const auto component=[&](double v) {
                const double x=v/std::sqrt(62.);
                return (rounded ? std::round(x*1.e4)/1.e4 : x)/Bohr;
            };
            for(int i=1;i<=2;++i) {
                const double r=i==1 ? -1.063 : 1.156;
                mol.atoms[i].SetPosition({component(2.*r),component(3.*r),component(7.*r)});
            }
        };
        MatrixXd D=MatrixXd::Zero(3,9);
        D.leftCols(3).setIdentity();
        D.rightCols(3)=-Eigen::Matrix3d::Identity();
        place(false);
        const auto exact=AnalyzeVibrations(mol,H,D);
        place(true);
        const auto rounded=AnalyzeVibrations(mol,H,D);
        require(rounded.rotor==Rotor::Linear && InfraredLines(rounded).size()==4 &&
            std::abs(rounded.intensities.sum()/exact.intensities.sum()-1.)<1.e-5,
            "Lost HCN bending intensity after rounding coordinates");
        require(AlignVibrations(mol,rounded,mol,rounded).J.isIdentity(1.e-8),
            "Rounded HCN modes rejected in their own frame");
        require(AnalyzeVibrations(mol,H,D,{},1.e-7).rigidRank==6, "Explicit rank threshold ignored");
    }

    void roundedTops()
    {
        // BH3, NH3 and CH3F with the transverse coordinates rounded in angstroms.
        for(unsigned z:{5u,7u,6u}) {
            Systems::Molecule mol;
            mol.atoms.emplace_back(z);
            mol.atoms[0].SetPosition({0.,0.,z==5 ? 0. : .35/Bohr});
            for(int i=0;i<3;++i) mol.atoms.emplace_back(1);
            mol.atoms[1].SetPosition({1./Bohr,0.,0.});
            mol.atoms[2].SetPosition({-.5/Bohr,.8660/Bohr,0.});
            mol.atoms[3].SetPosition({-.5/Bohr,-.8660/Bohr,0.});
            if (z==6) {
                mol.atoms.emplace_back(9);
                mol.atoms[4].SetPosition({0.,0.,1.74/Bohr});
            }
            const auto n=3*mol.atoms.size();
            const auto h=MatrixXd::Identity(n,n);
            const auto m=AnalyzeVibrations(mol,h,h.topRows(3));
            const int a=z==6 ? 1 : 0;
            require(m.rotor==(z==6 ? Rotor::Prolate : Rotor::Oblate) &&
                m.rotationalCm[a]==m.rotationalCm[a+1],"Rounded symmetric top classification");
            RotorModel model;
            model.band.zeta=.1;
            require(!RotationalBands(m,0.,nullptr,1.,1.,IRIntensityUnit::Relative,model).empty(),
                "Rounded top cannot use axial model");
            mol.atoms[1].SetPosition({1.01/Bohr,0.,0.});
            require(AnalyzeVibrations(mol,h).rotor==Rotor::Asymmetric,"True top asymmetry erased");
        }
    }

    void openShellIR(const Chemistry::Basis& basis)
    {
        // A real component of a degenerate pi orbital can rotate freely.
        // Compare the full Cartesian derivatives, including off-axis probes.
        SurfaceSpec s;
        s.restricted=false;
        auto& m=s.molecule;
        m.atoms={*basis.FindAtomByZ(8),*basis.FindAtomByZ(1)};
        m.atoms[1].SetPosition({0.,0.,1.83});
        m.alphaElectrons=5;
        m.betaElectrons=4;
        m.Init();
        DerivativeRequest r;
        r.hessian=r.dipoleJacobian=DerivativeMethod::Compare;
        r.extrapolate=true;
        const auto d=Differentiate(s,CoordinatesBohr(m),r);
        const auto modes=AnalyzeVibrations(m,d.hessian,d.dipoleJacobian);
        require(d.minimumStateOverlap>.99 && d.hessianComparison->maximum<1.e-5 &&
            d.dipoleComparison->maximum<1.e-5 && d.maxResidual<1.e-8 &&
            std::abs(modes.intensitiesKmPerMol[0]-58.486)<.01,
            "Open-shell OH response and numerical derivatives disagree");
        // The library also accepts uninitialized neutral populations.
        // MoleculeAt assigns the unpaired electron to the other spin.
        m.alphaElectrons=m.betaElectrons=0;
        r.hessian=r.dipoleJacobian=DerivativeMethod::Numerical;
        const auto automatic=Differentiate(s,CoordinatesBohr(m),r);
        require(automatic.minimumStateOverlap>.99 &&
            (automatic.hessian-d.hessian).cwiseAbs().maxCoeff()<1.e-5 &&
            (automatic.dipoleJacobian-d.dipoleJacobian).cwiseAbs().maxCoeff()<1.e-5,
            "Automatic OH populations lost the occupied-space anchor");
    }

    void spectrumSampling()
    {
        using namespace Spectral;
        const std::vector<WeightedLine> lines{ {.2,1.}, {.1,1.e-19}, {.2,2.}, {.1+1.e-9,1.e-18} };
        const auto plot = SampleLines(lines, SpectrumUnit::InverseCentimeter);
        require(plot.points.size() == 3 && plot.points[0].second == 1.e-19 &&
            plot.points[2].second == 3., "Unsorted or weak spectral lines");
        const auto grouped = SampleLines(lines, SpectrumUnit::InverseCentimeter,
            ElectronicSpectrum::LineShape::Stick,0.,{},nullptr,1.e-8,1.e-18);
        require(grouped.points.size() == 2, "Visibility applied before grouping");
        const auto density = SampleLines({{.01,2.}}, SpectrumUnit::InverseCentimeter,
            ElectronicSpectrum::LineShape::Gaussian, .0005);
        double area = 0.;
        for (std::size_t i = 1; i < density.points.size(); ++i) {
            const auto [x,y] = density.points[i];
            const auto [u,v] = density.points[i-1];
            area += .5 * (x-u)*(v+y);
        }
        require(std::abs(area - 2.) < 1.e-6, "Weighted profile area");
        const auto narrow = SampleLines({{.01,1.},{0.,10.}}, SpectrumUnit::HartreeEnergy,
            ElectronicSpectrum::LineShape::Lorentzian, 1.e-6,{0.,Hartree});
        area = 0.;
        for (std::size_t i = 1; i < narrow.points.size(); ++i) {
            const auto [x,y] = narrow.points[i];
            const auto [u,v] = narrow.points[i-1];
            area += .5 * (x-u)*(v+y);
        }
        const double exact = (std::atan(.99*2.e6)+std::atan(.01*2.e6))/std::acos(-1.);
        require(std::abs(area-exact) < 2.e-6, "Wide window distorted narrow Lorentzian area");

        std::vector<WeightedLine> crowded;
        for (int i = 0; i < 1200; ++i) {
            const double center = i < 600 ? .02+i*1.e-6 : .0205+i*1.e-9;
            crowded.push_back({center,.001});
        }
        for (auto shape : {ElectronicSpectrum::LineShape::Gaussian, ElectronicSpectrum::LineShape::Lorentzian}) {
            ElectronicSpectrum profile;
            profile.lineShape = shape;
            profile.fwhmHartree = .00001;
            const auto dense = SampleLines(crowded,SpectrumUnit::HartreeEnergy,shape,profile.fwhmHartree);
            require(!dense.points.empty(), "Empty dense profile");
            for (std::size_t k = 0; k < dense.points.size(); k += 53) {
                const auto [x,y] = dense.points[k];
                double ref = 0.;
                for (const auto& t : crowded) ref += t.weight * profile.getLineProfile(x-t.energyHartree);
                // Returned abscissae round-trip through eV. The narrow peak
                // reaches 5e4 per hartree and its slope amplifies the last bit.
                require(std::abs(y-ref) < 1.e-11*(1.+ref), "Dense band strength or missing wings");
            }
        }
    }

    void absoluteIntensityTests()
    {
        // A unit charge separation with a reduced mass of 1 u gives
        // |d(mu)/dQ|^2 = e^2/u. Reference values use the equivalent alpha^2 a0
        // conversion in https://github.com/psi4/psi4/blob/master/psi4/driver/qcdb/vib.py
        Systems::Molecule mol;
        mol.atoms.emplace_back(3);
        mol.atoms.emplace_back(1);
        mol.atoms[1].SetPosition({0.,0.,2.});
        const VectorXd masses = VectorXd::Constant(2,2.);
        MatrixXd D = MatrixXd::Zero(3,6);
        D(2,2) = -1.;
        D(2,5) = 1.;
        const MatrixXd H = D.transpose()*D;
        const auto m = AnalyzeVibrations(mol,H,D,masses);
        constexpr double expected = 974.8801098;
        constexpr auto absolute = IRIntensityUnit::KmPerMol;
        const auto relative = InfraredLines(m);
        const auto sticks = InfraredLines(m,-1.,nullptr,absolute);
        require(relative.size() == 1 && sticks.size() == 1 && m.intensitiesKmPerMol.size() == 1 &&
            std::abs(relative[0].weight * ElectronMassesPerU - 1.) < 1.e-12 &&
            sticks[0].energyHartree == relative[0].energyHartree &&
            sticks[0].weight == m.intensitiesKmPerMol[0] && std::abs(sticks[0].weight-expected) < 1.e-6,
            "Absolute harmonic intensity for a unit dipole derivative");
        const auto debye = AnalyzeVibrations(mol,H,(Bohr/DebyePerAtomicUnit)*D,masses);
        require(std::abs(debye.intensitiesKmPerMol[0]-42.2560615) < 1.e-6,
            "Absolute intensity per squared debye/angstrom per u");
        const auto heavy = AnalyzeVibrations(mol,H,D,2.*masses);
        require(std::abs(2.*heavy.intensitiesKmPerMol[0]-expected) < 1.e-6,
            "Isotope dependence of absolute harmonic intensity");
        require(AnalyzeVibrations(mol,H,MatrixXd::Zero(3,6),masses).intensitiesKmPerMol[0] == 0. &&
            AnalyzeVibrations(mol,H).intensitiesKmPerMol.size() == 0, "Dark and uncomputed IR intensities");
        mustReject([&] { InfraredLines(m,-1.,nullptr,static_cast<IRIntensityUnit>(42)); },
            "Unknown IR intensity unit accepted");
        mustReject([&] { AnalyzeVibrations(mol,H,1.e154*D,masses); },
            "Overflowed absolute IR intensity accepted");

        const auto resolved = InfraredLines(m,298.,nullptr,absolute);
        const auto bands = RotationalBands(m,298.,nullptr,1.,1.,absolute);
        const auto original = RotationalBands(m,298.);
        require(resolved.size() == bands.size() && bands.size() == original.size() && bands.size() > 1,
            "Changed number of rotational lines in km/mol");
        double sum = 0.;
        for (std::size_t i = 0; i < bands.size(); ++i) {
            require(bands[i].wavenumberCm == original[i].wavenumberCm && bands[i].weight == resolved[i].weight &&
                std::abs(bands[i].weight-original[i].weight*IRKmPerMolFactor) < 1.e-10,
                "Rotational line scaling in km/mol");
            sum += bands[i].weight;
        }
        require(std::abs(sum-expected) < 1.e-6, "Rotational band area in km/mol");
        const auto profile = Spectral::SampleLines(sticks,Spectral::SpectrumUnit::InverseCentimeter,
            Spectral::ElectronicSpectrum::LineShape::Gaussian,.0005);
        double area = 0.;
        for (std::size_t i = 1; i < profile.points.size(); ++i) {
            const auto [x,y] = profile.points[i];
            const auto [u,v] = profile.points[i-1];
            area += .5 * (x-u)*(v+y);
        }
        require(std::abs(area-expected) < 1.e-4, "Broadened band area in km/mol");
    }

    void automaticTopWeights()
    {
        // C2H4/STO-3G principal constants. A second, weak allowed band and a
        // roundoff-sized third band exercise the two distinct weight bounds.
        NormalModes top;
        top.rotor=Rotor::Asymmetric;
        top.rotationalCm << 4.98595494531,1.03260147993,.855438429353;
        top.frequenciesCm=Eigen::Vector3d(3000.,3200.,3400.);
        top.dipoleDerivatives=Eigen::Vector3d(1.,1.e-7,1.e-12).asDiagonal();
        top.intensities=top.dipoleDerivatives.colwise().squaredNorm().transpose();
        const auto automatic=RotationalBands(top,295.);
        Eigen::Vector3d total=Eigen::Vector3d::Zero();
        for(const auto& line:automatic) total[line.mode]+=line.weight;
        require(automatic.size()<300000 && !total[2] && std::abs(total[0]-1.)<4.e-12 &&
            std::abs(total[1]/top.intensities[1]-1.)<4.e-12,
            "Automatic top lost weak-band area or retained negligible components");

        RotorModel exact;
        exact.maxLowerJ=8;
        total.setZero();
        for(const auto& line:RotationalBands(top,295.,nullptr,1.,1.,IRIntensityUnit::Relative,exact))
            total[line.mode]+=line.weight;
        for(int i=0;i<3;++i)
            require(std::abs(total[i]/top.intensities[i]-1.)<1.e-12,
                "Explicit J cutoff did not retain the full set of bands");
    }

    void rotationalTests(const NormalModes& lih)
    {
        const auto sticks = InfraredLines(lih);
        require(sticks.size() == 1 && sticks[0].weight == lih.intensities[0], "Harmonic stick strength");
        const auto lines = RotationalBands(lih,298.);
        const double b = lih.rotationalCm[1], center = lih.frequenciesCm[0];
        double sum = 0., p1 = 0., r0 = 0.;
        for (const auto& line : lines) {
            const int j = line.lowerJ;
            const int delta = line.upperJ - j;
            const double expected = center + 2.*b*(delta > 0 ? j+1 : -j);
            require(std::abs(delta) == 1 && line.upperJ >= 0 &&
                std::abs(line.wavenumberCm - expected) < 1.e-10, "Parallel P/R branches");
            if (j == 1 && delta == -1) p1 = line.wavenumberCm;
            if (j == 0) r0 = line.wavenumberCm;
            sum += line.weight;
        }
        require(std::abs(r0 - p1 - 4.*b) < 1.e-10 && std::abs(sum / lih.intensities[0] - 1.) < 1.e-11,
            "Rotational strength or central gap");
        require(RotationalBands(lih,0.).size() == 1, "T=0 R(0)");
        for (const auto& line : RotationalBands(lih,298.,nullptr,1.,0.))
            require(line.lowerJ % 2 == 0, "Odd spin population");
        for (double t : {0.,1.e-5}) {
            const auto odd = RotationalBands(lih,t,nullptr,0.,1.);
            const double p=center-2.*b, r=center+4.*b;
            require(odd.size() == 2 && odd[0].lowerJ == 1 && odd[1].lowerJ == 1 &&
                std::abs(odd[0].weight/lih.intensities[0]-p/(p+2.*r)) < 1.e-12, "Odd-only J=1 population");
        }
        Systems::Molecule axis;
        axis.atoms.emplace_back(3);
        axis.atoms.emplace_back(1);
        axis.atoms[1].SetPosition({1.,2.,3.});
        MatrixXd D(3,6);
        D << Eigen::Matrix3d::Identity(),-Eigen::Matrix3d::Identity();
        D(1,1) += 1.e-7;
        const auto rotated = AnalyzeVibrations(axis, MatrixXd::Identity(6,6), D);
        const auto parallel = RotationalBands(rotated,298.);
        require(!parallel.empty(), "Missing parallel band after a rigid rotation");
        for (const auto& line : parallel)
            require(line.lowerJ != line.upperJ && !line.upperSublevel, "Forbidden diatomic Q branch from noise");
        auto marginal = rotated;
        marginal.marginal = 1;
        mustReject([&] { InfraredLines(marginal); }, "Marginal vibration labeled as an equilibrium spectrum");

        Systems::Molecule triatomic;
        triatomic.atoms.emplace_back(6);
        triatomic.atoms.emplace_back(8);
        triatomic.atoms.emplace_back(8);
        triatomic.atoms[1].SetPosition({ 2.,0.,0. });
        triatomic.atoms[2].SetPosition({-2.,0.,0. });
        MatrixXd H = MatrixXd::Identity(9,9);
        for (int i = 0; i < 9; i += 3) H(i,i) = 2.;
        MatrixXd Db = MatrixXd::Zero(3,9);
        Db(1,1) = Db(2,2) = 1.;
        Db(1,4) = Db(1,7) = Db(2,5) = Db(2,8) = -.5;
        const auto bend = AnalyzeVibrations(triatomic,H,Db);
        sum = 0.;
        double q = 0.;
        for (const auto& line : RotationalBands(bend,298.)) {
            require(line.upperJ >= 1, "Forbidden l=1,J=0");
            if (line.lowerJ == line.upperJ) q += line.weight;
            sum += line.weight;
        }
        require(q > 0. && std::abs(sum/bend.intensities.sum()-1.) < 1.e-12, "Perpendicular P/Q/R strengths");

        NormalModes top = lih;
        top.rotor = Rotor::Asymmetric;
        top.rotationalCm << 28.,15.,9.;
        top.dipoleDerivatives.col(0) = top.axes * Eigen::Vector3d(1.,2.,3.);
        top.intensities[0] = 14.;
        const auto cold = RotationalBands(top,0.);
        const double scale = 14./((center+24.)+4.*(center+37.)+9.*(center+43.));
        require(cold.size() == 3 && std::abs(cold[0].weight - (center+24.)*scale) < 1.e-12 &&
            std::abs(cold[1].weight - 4.*(center+37.)*scale) < 1.e-12 &&
            std::abs(cold[2].weight - 9.*(center+43.)*scale) < 1.e-12 &&
            std::abs(cold[0].wavenumberCm - center - 24.) < 1.e-10, "Rigid top principal axes");
        sum = 0.;
        for (const auto& line : RotationalBands(top,80.)) sum += line.weight;
        require(std::abs(sum-14.) < 1.e-10, "K-mixed line strength sum");
        // Nearly spherical and asymmetric rotors exercise high-J blocks
        // whose unscaled tridiagonal iterations can stall in roundoff.
        for (auto constants:{Eigen::Vector3d(5.24+2.e-15,5.24,5.24-2.e-15),Eigen::Vector3d(4.86,1.,.829)}) {
            top.rotationalCm=constants;
            top.frequenciesCm[0]=3000.;
            sum=0.;
            for (const auto& line:RotationalBands(top,100.)) sum+=line.weight;
            require(std::abs(sum-14.)<1.e-9, "High-J top lost intensity");
        }
        std::atomic_bool cancelled{true};
        mustReject([&] { InfraredLines(top,298.,&cancelled); }, "Rotor cancellation");
    }

    void bandTests()
    {
        using namespace Spectral;
        using Shape = ElectronicSpectrum::LineShape;
        const auto line = [](double cm, double weight) {
            return WeightedLine{cm/wavenumberPerHartree,weight};
        };
        const std::vector<WeightedLine> absorb{line(20000.,1.),line(22000.,.02)};
        const std::vector<WeightedLine> emit{line(17000.,20.),line(16000.,.5)};
        for (auto shape : {Shape::Gaussian, Shape::Lorentzian}) {
            const auto peak=CompareBands(absorb,emit,shape,5.);
            require(peak.shiftCm && std::abs(*peak.shiftCm-3000.)<1.e-5 &&
                std::abs(peak.emissionCm-17000.)<1.e-5 &&
                std::abs(peak.absorptionCm-20000.)<1.e-5 && peak.gridErrorCm<1.e-5,
                "Matched profile maxima or Stokes shift");
            const auto blended=CompareBands({line(9999.,1.),line(10001.,1.)},{line(10000.,1.)},shape,10.);
            require(blended.shiftCm && std::abs(*blended.shiftCm)<1.e-8,
                "Band maximum taken from a stick instead of the broadened profile");
            // An off-screen global maximum must not be replaced by a weaker visible one.
            const auto window=SpectrumRange{15000.,19500.}.toEV(SpectrumUnit::InverseCentimeter);
            const auto clipped=CompareBands({line(19000.,1.),line(20000.,2.)},emit,shape,10.,window);
            require(!clipped.shiftCm && clipped.diagnostic.find("clipped")!=std::string::npos,
                "Clipped Stokes maximum");
            const auto ambiguous=CompareBands({line(19000.,1.),line(20000.,1.)},emit,shape,10.);
            require(!ambiguous.shiftCm && ambiguous.diagnostic.find("Ambiguous")!=std::string::npos,
                "Equally bright peaks require an ambiguity flag");
            require(!CompareBands(absorb,{line(16000.,0.)},shape,5.).shiftCm,
                "Stokes estimate for a dark band");
        }
        require(!CompareBands(absorb,emit,Shape::Stick,0.).shiftCm,"Stick spectrum labeled as band maxima");
        std::atomic_bool stop{true};
        mustReject([&]{ CompareBands(absorb,emit,Shape::Gaussian,5.,{},&stop); },"Band comparison cancellation");
        mustReject([&]{ CompareBands(absorb,emit,Shape::Gaussian,0.); },"Zero-width band comparison");
    }

    void vibrationalSolverSelection()
    {
        using Solver=Spectral::CISAlgorithm;
        const auto automatic=Solver::Automatic, dense=Solver::Dense, dl=Solver::Davidson;
        auto vci=[&](int k, int n) {
            require(automaticVCIThreshold(k)==n && selectVCIAlgorithm(n-1,k,automatic)==dense &&
                selectVCIAlgorithm(n,k,automatic)==dl,"VCI preview or dispatch at crossover");
        };
        vci(2,64); vci(5,80); vci(10,128); vci(20,240); vci(40,464); vci(60,601);
        auto dvr=[&](int k, int n, bool probe=false) {
            require(automaticRadialThreshold(k,probe)==n && selectRadialAlgorithm(n-1,k,automatic,probe)==dense &&
                selectRadialAlgorithm(n,k,automatic,probe)==dl,"Radial preview or dispatch at crossover");
        };
        dvr(1,112); dvr(2,144); dvr(4,188); dvr(5,208); dvr(5,224,true);
        dvr(10,352); dvr(20,576); dvr(64,1216); dvr(96,1600); dvr(128,1984); dvr(256,2049);
        require(!automaticVCIThreshold(0) && selectVCIAlgorithm(165,0,automatic)==dense &&
            selectVCIAlgorithm(165,165,dl)==dense && selectVCIAlgorithm(165,10,dense)==dense &&
            selectVCIAlgorithm(165,20,dl)==dl && selectVCIAlgorithm(680,600,automatic)==dl &&
            selectRadialAlgorithm(512,512,dl)==dense && selectRadialAlgorithm(128,5,dl)==dl &&
            selectRadialAlgorithm(512,5,dense)==dense && selectRadialAlgorithm(2049,300,automatic)==dl,
            "Vibrational selection lost a complete request, override or dense limit");
    }

    void radialRecovery()
    {
        using Solver=Spectral::CISAlgorithm;
        const auto automatic=Solver::Automatic, dense=Solver::Dense, dl=Solver::Davidson;
        const auto stall=[] { throw CI::DavidsonConvergenceError("Iteration limit"); };
        // Simulate a late probe failure independently of platform-specific
        // numerical roundoff. Recovery must start the whole band again.
        int attempts=0;
        const auto recovered=DVR::withRecovery(maxDenseRadialPoints,automatic,nullptr,[&](Solver method) {
            ++attempts;
            const auto used=selectRadialAlgorithm(maxDenseRadialPoints,5,method,true);
            require(DVR::tryProbe(maxDenseRadialPoints,method,nullptr,[&] { if (used==dl) stall(); }),
                "Automatic discarded a recoverable cutoff probe");
            return used;
        });
        require(recovered==dense && attempts==2,"Automatic did not retry the full radial band densely");
        for (auto method : {dl,automatic}) {
            const int n=maxDenseRadialPoints+int(method==automatic);
            require(!DVR::tryProbe(n,method,nullptr,stall),"Unavailable radial probe reported as complete");
            try {
                DVR::withRecovery(n,method,nullptr,[&](Solver choice) {
                    if (choice==method) stall();
                });
                throw std::runtime_error("Forced or oversized radial job retried densely");
            } catch (const CI::DavidsonConvergenceError&) {}
        }
        require(!DVR::tryProbe(256,automatic,nullptr,[] { throw std::length_error("Probe workspace"); }),
            "Optional radial probe exhausted the workspace");
        struct InvalidResidual : std::runtime_error { using std::runtime_error::runtime_error; };
        try {
            DVR::withRecovery(256,automatic,nullptr,[&](Solver method) {
                if (method==automatic)
                    DVR::tryProbe(256,method,nullptr,[] { throw InvalidResidual("Failed residual check"); });
            });
            throw std::runtime_error("Radial probe concealed a failed physical residual check");
        } catch (const InvalidResidual&) {}
        std::atomic_bool stop{false};
        bool cancelled=false;
        attempts=0;
        try {
            DVR::withRecovery(256,automatic,&stop,[&](Solver method) {
                ++attempts;
                DVR::tryProbe(256,method,&stop,[&] { stop=true; stall(); });
            });
        } catch (const CI::DavidsonConvergenceError&) { throw; }
        catch (const std::runtime_error&) { cancelled=true; }
        require(cancelled && attempts==1,"Cancelled radial probe restarted the band");
    }

    void radialTests()
    {
        using Spectral::CISAlgorithm;
        constexpr double mass = 1000., omega = .01, shift = .4;
        const auto curve = [&](int n, double span) {
            DiatomicCurve c;
            c.radiiBohr = VectorXd::LinSpaced(n,4.-span,4.+span);
            c.lowerHartree = .05 * (c.radiiBohr.array()-4.).square() - 3.;
            c.upperHartree = .05 * (c.radiiBohr.array()-4.-shift).square() - 2.85;
            c.permanentDipole = c.radiiBohr.array() - 4.;
            return c;
        };
        for (const auto& c : {curve(61,3.),curve(121,3.),curve(141,3.5)}) {
            const auto lower = SolveRadial(c.radiiBohr,c.lowerHartree,mass,5);
            const auto upper = SolveRadial(c.radiiBohr,c.upperHartree,mass,5);
            require((RadialOverlaps(lower,lower) - MatrixXd::Identity(5,5)).norm() < 1.e-12,
                "Radial quadrature orthonormality");
            require(std::abs(lower.energiesHartree[4] + 3. - 4.5*omega) < 1.e-12 &&
                std::abs(std::pow(RadialOverlaps(lower,upper)(0,0),2) -
                std::exp(-.5*mass*omega*shift*shift)) < 1.e-11, "Harmonic DVR spacing or Franck-Condon factor");
            const auto emission = VibronicEmission(lower,upper,Eigen::RowVector3d(0.,2.,0.));
            const auto absorption = VibronicAbsorption(lower,upper,Eigen::RowVector3d(0.,2.,0.));
            const auto gridAbsorption = VibronicAbsorption(lower,upper,MatrixXd::Constant(c.radiiBohr.size(),1,2.));
            require(absorption.size()==5 && absorption[1].lowerV==0 && absorption[1].upperV==1 &&
                std::abs(absorption[1].energyHartree-.16)<1.e-11 &&
                std::abs(absorption[1].weight - (2./3.)*.16*emission[5].dipoleStrength)<1.e-11 &&
                std::abs(absorption[1].weight - gridAbsorption[1].weight)<1.e-11,
                "Cold radial absorption or signed grid integral");
            const auto power = VibronicEmission(lower,upper,MatrixXd::Constant(c.radiiBohr.size(),1,2.),{},true);
            require(emission.size() == 25 && std::abs(emission.front().dipoleStrength - 4.*std::exp(-.8)) < 1.e-11 &&
                std::abs(power[0].weight / emission[0].weight - .15) < 1.e-12, "Photon and power weights");
            const auto transitions = RadialInfrared(c,mass,4,2,2,300.);
            bool hot = false, overtone = false, p = false;
            for (const auto& t : transitions) {
                require(std::abs(t.lowerJ-t.upperJ) == 1 && t.upperV > t.lowerV && t.energyHartree > 0.,
                    "DVR branch selection");
                hot |= t.lowerV > 0 && t.weight > 0.;
                overtone |= t.upperV > t.lowerV+1;
                p |= t.lowerJ > t.upperJ;
            }
            require(hot && overtone && p, "DVR hot bands, overtones and P lines");
            const auto cold = RadialInfrared(c,mass,2,1,0,0.);
            require(cold.size() == 1 && std::abs(cold[0].weight - 1./mass) < 1.e-5 &&
                cold[0].energyHartree > omega, "Signed radial dipole and centrifugal term");
        }
        // Even and odd DST lengths, including a prime number of intervals.
        // Compare eigenvectors up to a sign on an asymmetric rotating surface.
        for (int points : {62, 129, 158, 257}) {
            auto c = curve(points,3.);
            c.lowerHartree.array() += .004*(c.radiiBohr.array()-4.).cube();
            auto solve = [&](CISAlgorithm algorithm) {
                return SolveRadial(c.radiiBohr,c.lowerHartree,mass,5,7,nullptr,1.e-6,algorithm);
            };
            const auto dense = solve(CISAlgorithm::Dense);
            const auto direct = solve(CISAlgorithm::Davidson);
            const auto automatic = solve(CISAlgorithm::Automatic);
            // Endpoints are walls. With five requested levels the 156-point
            // interior is still dense, but the 255-point interior is iterative.
            const bool iterative = points-2>=automaticRadialThreshold(5);
            require(dense.algorithm==CISAlgorithm::Dense && !dense.products &&
                direct.algorithm==CISAlgorithm::Davidson && direct.products>0 &&
                automatic.algorithm==(iterative ? CISAlgorithm::Davidson : CISAlgorithm::Dense) &&
                (automatic.products>0)==iterative &&
                automatic.energiesHartree.isApprox(dense.energiesHartree,1.e-11),
                "Radial eigensolver selection");
            require((dense.energiesHartree-direct.energiesHartree).norm()<1.e-11 &&
                (direct.edgeProbability-dense.edgeProbability).norm()<1.e-12 &&
                (RadialOverlaps(dense,direct).cwiseAbs()-MatrixXd::Identity(5,5)).norm()<1.e-9 &&
                (RadialOverlaps(direct,direct)-MatrixXd::Identity(5,5)).norm()<1.e-12,
                "Radial Davidson energies, tails or wavefunctions differ from dense DVR");
        }
        // The lowest tunnel doublet is indistinguishable in double precision.
        // A ground-state-only solve must return the same even wavefunction
        // as a solve containing both members, including on an iterative-only grid.
        for (int points : {257, 258, 2051}) {
            const auto symmetric = curve(points,3.);
            const auto& r = symmetric.radiiBohr;
            const VectorXd well = .1*((r.array()-4.).square()-1.).square();
            const auto single = SolveRadial(r,well,4000.,1,0,nullptr,1.e-6,CISAlgorithm::Davidson);
            const auto pair = SolveRadial(r,well,4000.,2,0,nullptr,1.e-6,CISAlgorithm::Davidson);
            auto checkParity = [&](const RadialLevels& levels) {
                const auto psi = levels.wavefunctions.col(0);
                require((psi-psi.reverse()).norm()<1.e-8 &&
                    std::abs(std::abs(RadialOverlaps(single,levels)(0,0))-1.)<1.e-10,
                    "Unresolved DVR doublet changed the ground-state Franck-Condon factor");
                if (levels.wavefunctions.cols()>1) {
                    const auto excited = levels.wavefunctions.col(1);
                    require((excited+excited.reverse()).norm()<1.e-8,
                        "Unresolved DVR doublet has the wrong excited-state parity");
                }
            };
            checkParity(single);
            checkParity(pair);
            if (points<=maxDenseRadialPoints+2) {
                checkParity(SolveRadial(r,well,4000.,2,0,nullptr,1.e-6,CISAlgorithm::Dense));
                // A tiny tilt splits the doublet and localizes the ground state.
                // Its small gap alone must not trigger a parity rotation.
                const VectorXd tilted = well.array()+1.e-9*(r.array()-4.);
                const auto ref = SolveRadial(r,tilted,4000.,2,0,nullptr,1.e-6,CISAlgorithm::Dense);
                const auto localized = SolveRadial(r,tilted,4000.,2,0,nullptr,1.e-6,CISAlgorithm::Davidson);
                require(localized.wavefunctions.col(0).tail(points/2).squaredNorm()*(r[1]-r[0])<1.e-8 &&
                    std::abs(std::abs(RadialOverlaps(ref,localized)(0,0))-1.)<1.e-8,
                    "DVR imposed reflection symmetry on a tilted well");
            }
        }
        // Scaling both kinetic and potential energy must leave the wavefunctions
        // invariant. A fixed tolerance in hartree accepts the initial Ritz vectors.
        {
            const auto c = curve(130,3.);
            const auto x = c.radiiBohr.array()-4.;
            const VectorXd potential = .05*x.square()+.000123*x.cube();
            const auto ref = SolveRadial(c.radiiBohr,potential,mass,1,0,nullptr,1.e-6,CISAlgorithm::Dense);
            const auto tiny = SolveRadial(c.radiiBohr,1.e-12*potential,1.e12*mass,1,0,nullptr,1.e-6,CISAlgorithm::Davidson);
            require(std::abs(1.e12*tiny.energiesHartree[0]-ref.energiesHartree[0])<1.e-11 &&
                std::abs(std::abs(tiny.wavefunctions.col(0).dot(ref.wavefunctions.col(0)))*
                    (c.radiiBohr[1]-c.radiiBohr[0])-1.)<1.e-10,
                "Radial Davidson converged prematurely at small energy scale");
        }
        // Two dense 16384-square arrays alone would exceed 4 GB.
        const auto fine = curve(maxRadialGridPoints,3.);
        const auto large = SolveRadial(fine.radiiBohr,fine.lowerHartree,mass,4);
        require(large.algorithm==CISAlgorithm::Davidson && large.products>0 &&
            large.wavefunctions.rows()==maxRadialGridPoints &&
            std::abs(large.energiesHartree[3]+3.-3.5*omega)<1.e-10 &&
            std::abs(RadialOverlaps(large,large)(0,0)-1.)<1.e-11,
            "Large matrix-free sine DVR harmonic oscillator");
        mustReject([&] { SolveRadial(fine.radiiBohr,fine.lowerHartree,mass,4,0,nullptr,1.e-6,CISAlgorithm::Dense); },
            "Radial dense grid limit");
        const auto huge = curve(maxRadialGridPoints+1,3.);
        mustReject([&] { SolveRadial(huge.radiiBohr,huge.lowerHartree,mass,1); }, "Radial grid limit");
        // The extra probes must predict the effects of three separate
        // extensions without changing the displayed lines or partition.
        auto c = curve(61,3.);
        c.permanentDipole.array() += .5*(c.radiiBohr.array()-4.).square();
        RadialDiagnostics d;
        const auto band = RadialInfrared(c,mass,2,1,1,2000.,nullptr,1.,3.,&d);
        RadialDiagnostics comparison;
        const auto iterative = RadialInfrared(c,mass,2,1,1,2000.,nullptr,1.,3.,&comparison,nullptr,CISAlgorithm::Davidson);
        require(comparison.algorithm==CISAlgorithm::Davidson && comparison.products>0 &&
            comparison.jCheckComplete && comparison.levelCheckComplete &&
            std::abs(comparison.nextJRatio-d.nextJRatio)<1.e-10 &&
            std::abs(comparison.nextVRatio-d.nextVRatio)<1.e-10 &&
            std::abs(comparison.nextLevelWeight-d.nextLevelWeight)<1.e-13 &&
            comparison.secondLevelWeight && d.secondLevelWeight &&
            std::abs(*comparison.secondLevelWeight-*d.secondLevelWeight)<1.e-13 && iterative.size()==band.size(),
            "Iterative radial cutoff probes");
        for (size_t i=0;i<band.size();++i)
            require(std::abs(iterative[i].energyHartree-band[i].energyHartree)<1.e-11 &&
                std::abs(iterative[i].weight-band[i].weight)<1.e-13,
                "Iterative radial weights or frequencies");
        const auto moreJ = RadialInfrared(c,mass,2,1,3,2000.,nullptr,1.,3.);
        const auto moreV = RadialInfrared(c,mass,3,2,1,2000.,nullptr,1.,3.);
        const auto moreLevels = RadialInfrared(c,mass,3,1,1,2000.,nullptr,1.,3.);
        double included = 0., extra = 0.;
        for (const auto& t : moreLevels) (t.upperV == 1 ? included : extra) += t.weight;
        require(band.size()==3 && d.jCheckComplete && d.levelCheckComplete &&
            d.nextJRatio>1. && d.nextVRatio>.1 && extra>1.e-6 &&
            std::abs(d.nextJRatio+1.-band[0].weight/moreJ[0].weight)<1.e-10 &&
            std::abs(d.nextVRatio+1.-band[0].weight/moreV[0].weight)<1.e-10 &&
            std::abs(d.includedWeight-included)<1.e-14 && std::abs(d.nextLevelWeight-extra)<1.e-14,
            "Radial J, lower v and final-level cutoff sensitivity");
        const auto lowest = [&](int j) {
            return SolveRadial(c.radiiBohr,c.lowerHartree,mass,1,j).energiesHartree[0];
        };
        const auto prob = [](const RadialTransition& t,double temperature) {
            const double net=temperature>0. ? -std::expm1(-t.energyHartree/(BoltzmannHartreePerK*temperature)) : 1.;
            return t.weight/(2.*t.energyHartree*t.dipoleStrength*net);
        };
        const double ratio = 9.*std::exp(-(lowest(1)-lowest(0))/(BoltzmannHartreePerK*2000.));
        require(band[0].lowerJ==0 && band[1].lowerJ==1 &&
            std::abs(prob(band[1],2000.)/prob(band[0],2000.)-ratio)<1.e-10 &&
            std::abs(prob(band[0],2000.)*(1.+ratio)-1.)<1.e-10, "Radial populations or stimulated emission");
        const auto scaled = RadialInfrared(c,mass,2,1,1,2000.,nullptr,1.e307,3.e307);
        for (size_t i=0; i<band.size(); ++i)
            require(std::abs(scaled.at(i).weight-band[i].weight)<1.e-14, "Radial spin-weight scale invariance");
        for (int j : {0,1}) {
            const auto even = RadialInfrared(c,mass,2,1,j,300.,nullptr,1.,0.,&d);
            require(even.size()==1 && even[0].lowerJ==0 && d.jCheckComplete && d.nextJRatio>1.,
                "Even-only population missed the next allowed J");
        }
        for (double t : {0.,1.e-6}) {
            const auto odd = RadialInfrared(c,mass,2,1,4,t,nullptr,0.,1.,&d);
            require(odd.size()==2 && d.nextJRatio==0. && d.nextVRatio==0. &&
                odd[0].upperJ==0 && odd[1].upperJ==2, "Cold odd-only radial branches");
            for (const auto& line : odd)
                require(line.lowerJ==1 && std::abs(prob(line,t)-1.)<1.e-12, "Cold radial normalization");
        }
        mustReject([&]{ RadialInfrared(c,mass,2,1,0,0.,nullptr,0.,1.); }, "No allowed lower J");
        mustReject([&]{ RadialInfrared(c,mass,2,1,1,0.,nullptr,0.,0.); }, "Zero radial spin weights");
        mustReject([&]{ RadialInfrared(c,mass,2,1,1,0.,nullptr,-1.,1.); }, "Negative radial spin weight");
        std::atomic_bool stop{true};
        mustReject([&]{ RadialInfrared(c,mass,2,1,1,300.,&stop,1.,1.,&d); }, "Radial cancellation");
        mustReject([&]{ SolveRadial(c.radiiBohr,c.lowerHartree,mass,2,0,&stop,1.e-6,CISAlgorithm::Davidson); },
            "DVR Davidson cancellation");
        mustReject([&]{ SolveRadial(c.radiiBohr,c.lowerHartree,mass,2,0,nullptr,1.e-6,CISAlgorithm(55)); },
            "Invalid radial solver");
        const auto narrow = curve(61,1.4);
        const auto clipped = RadialInfrared(narrow,mass,2,1,0,300.,nullptr,1.,1.,&d);
        require(clipped.size()==1 && !d.levelCheckComplete && d.jCheckComplete,
            "Clipped diagnostic level invalidated a valid radial band");
        const auto checkClipped = RadialInfrared(narrow,mass,2,1,0,300.,nullptr,1.,1.,&d,nullptr,CISAlgorithm::Davidson);
        require(checkClipped.size()==1 && !d.levelCheckComplete && d.jCheckComplete,
            "Iterative clipped diagnostic rejected a valid band");
        // A double well with a nearly degenerate J=1 pair. The outer wall
        // admits both levels at J=0,1 but fails for the J=2 population probe.
        auto shallow = curve(61,3.);
        const auto radius = shallow.radiiBohr.array();
        shallow.lowerHartree = .1*((radius-4.).square()-1.).square()-1./(mass*radius.square());
        shallow.lowerHartree.tail(1).setConstant(.01388);
        const auto partial = RadialInfrared(shallow,mass,2,1,0,300.,nullptr,1.,1.,&d);
        require(partial.size()==1 && !d.jCheckComplete && d.nextJRatio>0.,
            "Unavailable J probe discarded a valid line or the partial population check");
        auto bad = curve(61,.5);
        mustReject([&] { SolveRadial(bad.radiiBohr,bad.lowerHartree,mass,4); }, "Clipped turning points");
        mustReject([&] { SolveRadial(bad.radiiBohr,bad.lowerHartree,mass,4,0,nullptr,1.e-6,CISAlgorithm::Davidson); },
            "Iterative clipped turning points");
        bad = curve(9,3.);
        // A sampled delta-like state passes the spatial tail check alone
        // with an edge probability below 3e-7 but misses the ZPE by 47%.
        mustReject([&] { SolveRadial(bad.radiiBohr,bad.lowerHartree,mass,1); }, "Unresolved DVR grid");
        mustReject([&] { SolveRadial(bad.radiiBohr,bad.lowerHartree,mass,1,0,nullptr,1.e-6,CISAlgorithm::Davidson); },
            "Iterative unresolved DVR grid");
        auto compact = curve(25,3.);
        auto small = SolveRadial(compact.radiiBohr,compact.lowerHartree,mass,1);
        require(std::abs(small.energiesHartree[0]+3.-.005) < 1.e-8, "Resolved small DVR grid");
        small.wavefunctions *= 2.;
        mustReject([&] { RadialOverlaps(small,small); }, "Unnormalized radial states");
        bad = curve(61,3.);
        bad.radiiBohr[13] += .02;
        mustReject([&] { SolveRadial(bad.radiiBohr,bad.lowerHartree,mass,4); }, "Broken radial scan");
    }

    void vibronicTests(const NormalModes& m)
    {
        require(VibronicStateCount(3,6,true)==84 && VibronicStateCount(3,6,false)==343 &&
            VibronicStateCount(20,0,true)==1 && VibronicStateCount(20,0,false)==1,
            "Per-mode versus total quantum cutoff");
        mustReject([&]{ VibronicStateCount(18,6,true); },"Oversize Duschinsky table passed preflight");
        mustReject([&]{ VibronicStateCount(1,-1,false); },"Negative IMDHO cutoff passed preflight");
        const auto gaps = EmissionGaps(-10.,-9.75,-9.98,-9.80,.015,.013);
        require(std::abs(gaps.absorption - .25) < 1.e-12 && std::abs(gaps.emission - .18) < 1.e-12 &&
            std::abs(gaps.adiabatic - .20) < 1.e-12 && std::abs(gaps.relaxation - .07) < 1.e-12 &&
            gaps.zeroZero && std::abs(*gaps.zeroZero - .198) < 1.e-12, "Electronic relaxation energies");
        require(!EmissionGaps(-10.,-9.75,-9.98,-9.80).zeroZero, "Inferred uncomputed ZPE");
        const auto zero = DisplacedOscillators(m,VectorXd::Zero(6));
        require(zero.retainedProbability == 1. && HarmonicEmission(zero,.2,1.).size() == 1,
            "Zero-displacement emission");
        const auto noShift=Spectral::CompareBands(HarmonicAbsorption(zero,.2,2.),HarmonicEmission(zero,.2,1.),
            Spectral::ElectronicSpectrum::LineShape::Gaussian,50.);
        require(noShift.shiftCm && std::abs(*noShift.shiftCm)<1.e-8,
            "Zero-displacement Stokes shift");
        const auto u = m.cartesianModes.col(0);
        const double omega = zero.frequenciesHartree[0];
        const VectorXd gradient = -std::sqrt(1.6*omega*omega*omega) * u / u.squaredNorm();
        const auto model = DisplacedOscillators(m,gradient,24);
        require(std::abs(model.retainedProbability-1.) < 1.e-12 &&
            std::abs(model.huangRhys[0]-.8) < 1.e-12 && model.shifts[0] > 0. &&
            std::abs(model.poisson(0,0)-std::exp(-.8)) < 1.e-12, "Huang-Rhys factors and progression");
        const auto photons = HarmonicEmission(model,.2,1.);
        const auto absorption = HarmonicAbsorption(model,.2,1.);
        require(absorption.size() >= 2 && std::abs(absorption[1].weight / absorption[0].weight -
            .8*(.2+omega)/.2)<1.e-12,"IMDHO absorption oscillator strength");
        require(photons.size() >= 2 && std::abs(photons[1].weight / photons[0].weight -
            .8*std::pow((.2-omega)/.2,3)) < 1.e-12, "Vibronic photon-rate weighting");
    }

    void scanTests(const Chemistry::Basis& basis)
    {
        SurfaceSpec s;
        s.molecule.atoms = {*basis.FindAtomByZ(1),*basis.FindAtomByZ(1)};
        s.molecule.atoms[1].SetPosition({0.,0.,1.4});
        s.molecule.Init();
        const auto radius = VectorXd::LinSpaced(5,1.3,1.5);
        const auto g = ScanDiatomic(s,radius);
        s.method = PostHFMethod::CIS;
        const auto e = ScanDiatomic(s,radius);
        require(std::abs(g.lowerHartree[2] + 1.116714325063) < 1.e-10 &&
            (g.lowerHartree - e.lowerHartree).norm() < 1.e-10 && g.permanentDipole.norm() < 1.e-10 &&
            std::abs(e.upperHartree[2] - g.lowerHartree[2] - .94742258) < 1.e-7 &&
            (e.transitionDipole.col(2).array()*e.transitionDipole(0,2) > 0.).all() &&
            e.stateOverlap.minCoeff() > .99, "Tracked H2 potential and phase-aligned dipole grid");
        s.method = PostHFMethod::FCI;
        s.ci.twiceSpin = CISettings::allSpins;
        s.quantity = CIScanQuantity::ExcitedTotal;
        const auto triplet = ScanDiatomic(s,radius);
        require((triplet.matchedRoots.array()==1).all() && triplet.lowerSpinSquared.norm()<1.e-10 &&
            (triplet.upperSpinSquared.array()-2.).abs().maxCoeff()<1.e-10 &&
            triplet.transitionDipole.isZero(0.),"Forbidden H2 triplet intensity on a spin-free curve");
    }

    void frameTests()
    {
        Systems::Molecule ground;
        ground.atoms.emplace_back(8);
        ground.atoms.emplace_back(1);
        ground.atoms.emplace_back(1);
        ground.atoms[1].SetPosition({ 1.5, 1., 0.});
        ground.atoms[2].SetPosition({-1.5, 1., 0.});
        auto excited = ground;
        const auto g = AnalyzeVibrations(ground,MatrixXd::Identity(9,9));
        auto e = g;
        Eigen::Matrix3d R;
        R << 0.,1.,0., 0.,0.,1., 1.,0.,0.;
        const Eigen::Vector3d shift(.5,-3.,2.);
        for (int i = 0; i < 3; ++i) {
            const auto& p = ground.atoms[i].position;
            const Eigen::Vector3d q = R*Eigen::Vector3d(p.X,p.Y,p.Z) + shift;
            excited.atoms[i].SetPosition({q[0],q[1],q[2]});
            e.modes.middleRows(3*i,3) = R*g.modes.middleRows(3*i,3);
        }
        e.modes.col(0) *= -1.;
        mustReject([&] { AlignVibrations(ground,g,excited,g); }, "Modes in a stale Cartesian frame");
        const auto aligned = AlignVibrations(ground,g,excited,e);
        require((aligned.rotation-R.transpose()).norm() < 1.e-12 && aligned.K.norm() < 1.e-11 &&
            std::abs(aligned.J(0,0)+1.) < 1.e-12, "Mass-weighted fit and mode phase");
        const auto id = FranckCondonFactors(aligned,3,3);
        require(id.factors.rows() == 20 && id.factors.isIdentity(1.e-11), "Identical rotated spectra");

        DuschinskyTransform t;
        t.J.resize(2,2);
        t.J << .6,.8,-.8,.6;
        t.K = VectorXd::Zero(2);
        t.groundOmega = t.excitedOmega = VectorXd::Constant(2,.01);
        const auto mixed = FranckCondonFactors(t,3,3);
        require((mixed.amplitudes.block<2,2>(1,1)-t.J.transpose()).norm() < 1.e-12 &&
            (mixed.factors.colwise().sum().array()-1.).abs().maxCoeff() < 1.e-12,
            "Rotated oscillator one-quantum manifold");
        t.J = MatrixXd::Identity(1,1);
        t.K = VectorXd::Constant(1,std::sqrt(160.));
        t.groundOmega = t.excitedOmega = VectorXd::Constant(1,.01);
        const auto displaced = FranckCondonFactors(t,20,1);
        require(std::abs(displaced.factors(0,0)-std::exp(-.8)) < 1.e-12 &&
            std::abs(displaced.factors(1,0)-.8*std::exp(-.8)) < 1.e-12 &&
            std::abs(displaced.factors.col(1).sum()-1.) < 1.e-12, "Displaced oscillator vs radial DVR");
        const auto band = DuschinskyEmission(displaced,.15,4.);
        const auto row = FranckCondonFactors(t,0,20);
        const auto absorption = DuschinskyAbsorption(row,.15,4.);
        require(row.factors.rows()==1 && absorption.size()==21 &&
            std::abs(absorption[1].weight-(2./3.)*.16*4.*.8*std::exp(-.8))<1.e-12,
            "Duschinsky cold absorption row");
        require(std::abs(band[1].weight / band[0].weight - .8*std::pow(14./15.,3)) < 1.e-12,
            "Duschinsky progression weights");
        t.K.setZero();
        t.excitedOmega[0] = .04;
        const auto squeezed = FranckCondonFactors(t,2);
        const auto up = DuschinskyAbsorption(FranckCondonFactors(t,0,2),.15,4.);
        require(up.size()==2 && std::abs(up[1].energyHartree-.23)<1.e-12 &&
            std::abs(up[1].weight-(2./3.)*.23*4.*.144)<1.e-12,
            "Absorption used the ground vibrational spacing");
        require(std::abs(squeezed.factors(0,0)-.8) < 1.e-12 && squeezed.factors(1,0) == 0. &&
            std::abs(squeezed.factors(2,0)-.144) < 1.e-12, "Unequal-curvature Gaussian overlap");
        t.J.setZero();
        mustReject([&] { FranckCondonFactors(t,3); }, "Singular frame overlap");
    }
}

void runVibrationTests(const std::filesystem::path& sto)
{
    Chemistry::Basis basis;
    basis.Load(sto.string());
    spectrumSampling();
    absoluteIntensityTests();
    bandTests();
    const auto h2 = radialFixture(basis,1,1.34591936);
    const auto lih = radialFixture(basis,3,3.);
    require(std::abs(h2.frequenciesCm[0] - 5481.24) < .02 && h2.intensities[0] < 1.e-18 &&
        lih.intensities[0] > 1.e-8, "H2 curvature, dark H2 or bright LiH");
    modeCounts();
    roundedTops();
    openShellIR(basis);
    automaticTopWeights();
    rotationalTests(lih);
    vibrationalSolverSelection();
    radialRecovery();
    radialTests();
    vibronicTests(lih);
    scanTests(basis);
    frameTests();
    std::cout << "IR, rotors, tracked DVR grid, harmonic and Duschinsky emission passed. H2 "
        << h2.frequenciesCm[0] << " cm^-1\n";
}
