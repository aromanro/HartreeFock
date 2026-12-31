#pragma once

#include "Constants.h"
#include "CoupledLinear.h"
#include "Vibrations.h"
#include <Eigen/Eigenvalues>
#include <Eigen/QR>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

namespace {
// SolveRadial checks the physical states for confinement and resolution.
// The response uses the full sine DVR space, including virtual box states
// that would fail those checks as individual spectroscopic levels.
Eigen::MatrixXd radialBox(const HartreeFock::DiatomicCurve& curve)
{
    const int n = int(curve.radiiBohr.size())-2;
    if (n>HartreeFock::maxDenseRadialPoints)
        throw std::length_error("The rotor comparison requires at most 2048 interior radial points");
    const double h = curve.radiiBohr[1]-curve.radiiBohr[0];
    const double base = curve.lowerHartree.minCoeff();
    Eigen::MatrixXd sine(n,n);
    Eigen::VectorXd kinetic(n);
    for (int k=0; k<n; ++k) {
        const double p = std::numbers::pi*(k+1)/(h*(n+1));
        kinetic[k] = p*p/(2.*curve.reducedMass);
        for (int i=0; i<n; ++i)
            sine(i,k) = std::sqrt(2./(n+1))*std::sin(std::numbers::pi*(k+1)*(i+1)/(n+1));
    }
    Eigen::MatrixXd H = sine*kinetic.asDiagonal()*sine.transpose();
    H.diagonal().array() += curve.lowerHartree.segment(1,n).array()-base;
    return H;
}

// Differentiate the two J=0 eigenstates with respect to X=J(J+1).
Eigen::Vector2d radialResponse(const HartreeFock::DiatomicCurve& curve,
                               const HartreeFock::RadialLevels& v)
{
    const int n = int(v.radiiBohr.size())-2;
    const double h = v.radiiBohr[1]-v.radiiBohr[0];
    const double base = curve.lowerHartree.minCoeff();
    const auto H = radialBox(curve);
    const Eigen::VectorXd B = .5/curve.reducedMass/v.radiiBohr.segment(1,n).array().square();
    const Eigen::MatrixXd psi = std::sqrt(h)*v.wavefunctions.middleRows(1,n).leftCols(2);
    Eigen::Vector2d response;
    for (int i=0; i<2; ++i) {
        const auto state = psi.col(i);
        Eigen::MatrixXd A = -H;
        A.diagonal().array() += v.energiesHartree[i]-base;
        if ((A*state).norm()>1.e-10 || std::abs(state.squaredNorm()-1.)>1.e-10)
            throw std::runtime_error("Inconsistent J=0 radial eigenstate");
        // Project out the pole at E_i. The resulting signed response is
        // sum_{n != i} |n><n|B|i>/(E_i-E_n), orthogonal to |i>.
        A.noalias() += state*state.transpose();
        Eigen::VectorXd rhs = B.asDiagonal()*state;
        rhs -= state*state.dot(rhs);
        const Eigen::VectorXd delta = A.colPivHouseholderQr().solve(rhs);
        if (!delta.allFinite() || (A*delta-rhs).norm()>1.e-12 || std::abs(state.dot(delta))>1.e-10)
            throw std::runtime_error("Invalid radial centrifugal response");
        response[i] = delta.dot(curve.permanentDipole.segment(1,n).asDiagonal()*psi.col(1-i));
    }
    return response;
}

// Contraction test of the linear solver. Project the centrifugal potential
// and the whole signed dipole curve onto the same J=0 radial eigenstates.
// The complete box is a change of basis for the separate radial solver.
void fluorideCoupled(const HartreeFock::DiatomicCurve& curve,const HartreeFock::RadialLevels& v,
                     double temperature,int states)
{
    using namespace HartreeFock;
    const int n=int(curve.radiiBohr.size())-2;
    if(states<2 || states>n) throw std::invalid_argument("Request 2 through grid size minus 2 coupled states.");
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> box(radialBox(curve));
    if(box.info()!=Eigen::Success || (box.eigenvalues().head(2).array()+curve.lowerHartree.minCoeff()
        -v.energiesHartree.head(2).array()).abs().maxCoeff()>1.e-10)
        throw std::runtime_error("Inconsistent J=0 energies in contracted HF basis.");
    const auto phi=box.eigenvectors().leftCols(states);
    const double cm=Spectral::wavenumberPerHartree;
    const Eigen::VectorXd e=cm*(box.eigenvalues().head(states).array()-box.eigenvalues()[0]);
    const Eigen::VectorXd b=(.5*cm/curve.reducedMass)/curve.radiiBohr.segment(1,n).array().square();
    const Eigen::MatrixXd B=phi.transpose()*b.asDiagonal()*phi;
    const Eigen::MatrixXd mu=phi.transpose()*curve.permanentDipole.segment(1,n).asDiagonal()*phi;
    const auto lines=detail::CoupledDiatomicBands(e,B,mu,temperature,13);
    std::cout << "line,lower_J,upper_J,cm_inv,weight\n";
    for (const auto& t:lines)
        std::cout << (t.upperJ>t.lowerJ ? "R(" : "P(") << t.lowerJ << ")," << t.lowerJ << ','
                  << t.upperJ << ',' << t.wavenumberCm << ',' << t.weight << '\n';
}

// A controlled test of the general optical splitter. Derive both B values
// and the J=0 transition strength from the same radial Hamiltonian. Nothing
// in this calculation reads a measured position or intensity.
void fluorideRotor(const HartreeFock::DiatomicCurve& curve, const HartreeFock::RadialLevels& v,
                   double temperature)
{
    using namespace HartreeFock;
    const double h = v.radiiBohr[1] - v.radiiBohr[0];
    const double gap = v.energiesHartree[1] - v.energiesHartree[0];
    const double dipole = h * v.wavefunctions.col(0).dot(
        curve.permanentDipole.asDiagonal() * v.wavefunctions.col(1));
    // Populate v=0 only, as in the direct radial calculation.
    const double strength = 2.*gap*dipole*dipole * -std::expm1(-gap/(temperature*BoltzmannHartreePerK));
    const auto constants = [&](int i) {
        const double b = Spectral::wavenumberPerHartree * h / (2.*curve.reducedMass) *
            (v.wavefunctions.col(i).array()/v.radiiBohr.array()).square().sum();
        return Eigen::Vector3d(0.,b,b);
    };
    NormalModes m;
    m.rotor = Rotor::Linear;
    m.rotationalCm = constants(0);
    m.frequenciesCm = Eigen::VectorXd::Constant(1,gap*Spectral::wavenumberPerHartree);
    m.intensities = Eigen::VectorXd::Constant(1,strength);
    if (!(strength>0.)) throw std::runtime_error("Expected a bright HF fundamental");
    m.dipoleDerivatives = std::copysign(std::sqrt(strength),dipole)*Eigen::Vector3d::UnitX();
    RotorModel model;
    model.band.upper.constantsCm = constants(1);
    model.maxLowerJ = 13;
    const auto split = [&](RotationalWeight rule) {
        return RotationalBands(m,temperature,nullptr,1.,1.,IRIntensityUnit::KmPerMol,
                               model,LinearPolarization::TransitionDipole,rule);
    };
    const auto angular = split(RotationalWeight::Angular);
    const auto absorption = split(RotationalWeight::Absorption);
    const Eigen::Vector2d response = radialResponse(curve,v);
    const double scale = std::sqrt(strength)/std::abs(dipole);
    auto& hw = m.hermanWallis.emplace_back();
    for (int a : {1,2}) {
        hw.lower[0](a,a) = scale*response[0];
        hw.upper[0](a,a) = scale*response[1];
    }
    const auto corrected = split(RotationalWeight::Absorption);
    if (angular.size()!=absorption.size() || corrected.size()!=absorption.size())
        throw std::runtime_error("Mismatched rotor lines");
    std::cerr << "B0 " << m.rotationalCm[1] << ", B1 " << (*model.band.upper.constantsCm)[1]
              << " cm^-1, band " << strength*IRKmPerMolFactor << " km/mol\n"
              << "Relative Herman-Wallis amplitude coefficients (lower, upper) "
              << response[0]/dipole << ", " << response[1]/dipole << '\n';
    std::cout << "line,lower_J,upper_J,cm_inv,angular_km_mol,absorption_km_mol,herman_wallis_km_mol\n";
    for (size_t i=0; i<absorption.size(); ++i) {
        const auto& t = absorption[i];
        if (t.lowerJ!=angular[i].lowerJ || t.upperJ!=angular[i].upperJ ||
            t.wavenumberCm!=angular[i].wavenumberCm || t.lowerJ!=corrected[i].lowerJ ||
            t.upperJ!=corrected[i].upperJ || t.wavenumberCm!=corrected[i].wavenumberCm)
            throw std::runtime_error("Rotational weighting changed a line center");
        const double ratio = 1.+(response[0]*t.lowerJ*(t.lowerJ+1.)+response[1]*t.upperJ*(t.upperJ+1.))/dipole;
        if (!(std::abs(corrected[i].weight/t.weight-ratio*ratio)<1.e-10))
            throw std::runtime_error("Incorrect first-order rotational transition moment");
        std::cout << (t.upperJ>t.lowerJ ? "R(" : "P(") << t.lowerJ << ")," << t.lowerJ << ','
                  << t.upperJ << ',' << t.wavenumberCm << ',' << angular[i].weight << ',' << t.weight
                  << ',' << corrected[i].weight << '\n';
    }
}
}
