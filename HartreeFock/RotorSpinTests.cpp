#include "Vibrations.h"
#include "Molecule.h"
#include <cmath>
#include <stdexcept>

namespace {
    using namespace HartreeFock;

    void require(bool test, const char* message)
    {
        if (!test) throw std::runtime_error(message);
    }

    template<class F>
    void mustReject(F f)
    {
        try { f(); }
        catch (const std::invalid_argument&) { return; }
        throw std::runtime_error("Accepted unsupported rotor spin weights.");
    }

    Systems::Molecule water(double halfSpan)
    {
        // Translated and rotated. Changing the angle moves the exchange
        // axis between the a and b labels of the asymmetric rotor.
        Systems::Molecule m;
        m.atoms.emplace_back(8);
        m.atoms.emplace_back(1);
        m.atoms.emplace_back(1);
        m.atoms[0].SetPosition({1.,-2.,3.});
        for (int i = 1; i < 3; ++i) {
            const double x = i == 1 ? halfSpan : -halfSpan;
            m.atoms[i].SetPosition({1.+.8*x,-1.4+.48*x,3.8-.36*x});
        }
        return m;
    }

    // Independent low-J check using the standard J_Ka,Kc ordering.
    int exchange(int axis, int j, int level)
    {
        const int ka = (level+1)/2, kc = j-level/2;
        const int exponent = axis == 0 ? ka : axis == 1 ? ka+kc : kc;
        return exponent%2 ? -1 : 1;
    }

    void checkTop(NormalModes m, int axis)
    {
        require(m.rotor == Rotor::Asymmetric && m.exchangeAxis == axis,
            "Missed equivalent hydrogens under a principal-axis half-turn.");

        // One bright band with transition moment along the C2 axis.
        // Only the rotational part contributes to its exchange parity.
        m.rotationalCm << 27.,14.,9.;
        m.frequenciesCm = Eigen::VectorXd::Constant(1,3000.);
        m.dipoleDerivatives = m.axes.col(axis);
        m.intensities = Eigen::VectorXd::Ones(1);
        const auto cold = RotationalBands(m,0.,nullptr,1.,3.);
        require(cold.size() == 1 && cold.front().upperJ == 1 && cold.front().upperSublevel == axis &&
            cold.front().exchangeParity == 1 && std::abs(cold.front().weight-1.) < 1.e-12,
            "Cold symmetric C2 state or dipole-axis assignment.");
        for (double t : {0.,1.e-5}) {
            const auto ortho = RotationalBands(m,t,nullptr,0.,1.);
            double sum = 0.;
            for (const auto& line : ortho) {
                require(line.lowerJ == 1 && line.lowerSublevel == (axis == 0 ? 1 : 0) &&
                    line.exchangeParity == -1, "Odd-only top did not use the lowest allowed sublevel.");
                sum += line.weight;
            }
            require(std::abs(sum-1.) < 1.e-12, "Unnormalized cold asymmetric-top band.");
        }

        const double temperature = 40.;
        const double kT = temperature*BoltzmannHartreePerK*Spectral::wavenumberPerHartree;
        const auto warm = RotationalBands(m,temperature,nullptr,1.,3.);
        double sum = 0., ground = 0., first[3]{};
        for (const auto& line : warm) {
            if (line.lowerJ <= 3) {
                require(line.exchangeParity == exchange(axis,line.lowerJ,line.lowerSublevel) &&
                    line.exchangeParity == exchange(axis,line.upperJ,line.upperSublevel),
                    "C2 parity, energy order or parallel transition selection.");
            }
            // Remove photon and stimulated-emission factors before
            // comparing the population of each lower rotational state.
            const double nu=line.wavenumberCm;
            const double angular=line.weight/(nu*(-std::expm1(-nu/kT)));
            if (line.lowerJ == 0) ground += angular;
            if (line.lowerJ == 1) first[line.lowerSublevel] += angular;
            sum += line.weight;
        }
        require(std::abs(sum-1.) < 1.e-11 && ground > 0., "Missing asymmetric rotor band strength.");
        for (int i = 0; i < 3; ++i) {
            const double energy = m.rotationalCm.sum()-m.rotationalCm[i];
            const double spin = i == axis ? 1. : 3.;
            require(std::abs(first[i]/ground - 3.*spin*std::exp(-energy/kT)) < 1.e-11,
                "Incorrect magnetic or nuclear spin multiplicity for a J=1 sublevel.");
        }

        // An antisymmetric vibration changes the rotor exchange parity.
        // Excluding antisymmetric initial states must still allow these final states.
        m.dipoleDerivatives = m.axes.col((axis+1)%3);
        const auto even = RotationalBands(m,temperature,nullptr,1.,0.);
        sum = 0.;
        for (const auto& line : even) {
            require(line.exchangeParity == 1, "Excluded antisymmetric state was populated.");
            if (line.lowerJ <= 3) require(exchange(axis,line.upperJ,line.upperSublevel) == -1,
                "C2 perpendicular transition did not change rotational parity.");
            sum += line.weight;
        }
        require(std::abs(sum-1.) < 1.e-11, "Lost perpendicular strength from a symmetric lower state.");
    }
}

void runRotorSpinTests()
{
    const Eigen::MatrixXd h = Eigen::MatrixXd::Identity(9,9);
    auto wide = water(1.5);
    checkTop(AnalyzeVibrations(wide,h),1);
    checkTop(AnalyzeVibrations(water(.4),h),0);

    auto mass = IsotopeMasses(wide);
    mass[1] = 2.01410177812;
    const auto hdo = AnalyzeVibrations(wide,h,h.topRows(3),mass);
    require(hdo.exchangeAxis < 0, "Isotope substitution retained exchange symmetry.");
    mustReject([&] { RotationalBands(hdo,50.,nullptr,1.,3.); });
    const auto unweighted = RotationalBands(hdo,0.);
    const auto scaled = RotationalBands(hdo,0.,nullptr,1.e308,1.e308);
    require(!unweighted.empty() && scaled.size() == unweighted.size(), "Missing unweighted top lines.");
    for (size_t i = 0; i < scaled.size(); ++i)
        require(scaled[i].exchangeParity == 0 && scaled[i].weight == unweighted[i].weight,
            "Equal spin weights changed a top without a supported exchange.");
    const auto supported = AnalyzeVibrations(water(1.5),h,h.topRows(3));
    mustReject([&] { RotationalBands(supported,0.,nullptr,1.e-250,1.e308); });
    mustReject([&] { RotationalBands(supported,0.,nullptr,0.,0.); });

    auto asymmetric = wide;
    asymmetric.atoms[2].SetPosition({-0.1,-2.12,4.34});
    require(AnalyzeVibrations(asymmetric,h).exchangeAxis < 0, "Assigned exchange to unequal bond lengths.");
    wide.atoms[2].Z = 9;
    require(AnalyzeVibrations(wide,h,{},Eigen::Vector3d(16.,1.,1.)).exchangeAxis < 0,
        "Assigned exchange to different elements with equal mass overrides.");

    // Two distinct pairs exchanged about different axes need more than two weights.
    Systems::Molecule cross;
    for (unsigned z : {1u,1u,8u,8u}) cross.atoms.emplace_back(z);
    cross.atoms[0].SetPosition({1.,0.,0.});
    cross.atoms[1].SetPosition({-1.,0.,0.});
    cross.atoms[2].SetPosition({0.,2.,0.});
    cross.atoms[3].SetPosition({0.,-2.,0.});
    require(AnalyzeVibrations(cross,Eigen::MatrixXd::Identity(12,12)).exchangeAxis < 0,
        "Multiple equivalent pairs treated as one exchange.");

    // At finite temperature an almost fully antisymmetric population
    // must use the dominant species to bound the omitted thermal tail.
    // A bound referenced only to the 1e-300 ground weight exceeds J=96.
    auto warm=supported;
    warm.rotationalCm << 28.,15.,9.;
    warm.frequenciesCm=Eigen::VectorXd::Constant(1,40000.);
    warm.dipoleDerivatives=warm.axes.col(1);
    warm.intensities=Eigen::VectorXd::Ones(1);
    const auto lines=RotationalBands(warm,200.,nullptr,1.e-300,1.);
    double sum=0.;
    for (const auto& line:lines) sum+=line.weight;
    require(std::abs(sum-1.)<1.e-10,"Incorrect thermal cutoff for nearly pure odd spin species.");
    warm.intensities[0]=-1.;
    mustReject([&] { InfraredLines(warm); });
    mustReject([&] { RotationalBands(warm,0.); });
}
