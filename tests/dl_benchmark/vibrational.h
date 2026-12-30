#pragma once

#include "Anharmonic.h"
#include "Vibrations.h"
#include <algorithm>
#include <stdexcept>
#include <string>

namespace bench {
    // Same three-mode field as partialVCI in AnharmonicTests.cpp. Changing
    // the total quanta grows the product basis without changing the model.
    inline HartreeFock::AnharmonicField coupledModes()
    {
        HartreeFock::AnharmonicField f;
        f.modes = {0, 1, 2};
        f.frequenciesCm = Eigen::Vector3d(713., 998., 1331.);
        f.cubicCm.setZero(3, 9);
        f.quarticCm.setZero(9, 9);
        f.cubicCm(0,0) = 90.;
        f.cubicCm(0,1) = f.cubicCm(0,3) = f.cubicCm(1,0) = -34.;
        f.quarticCm(0,0) = 48.;
        f.quarticCm(4,4) = 21.;
        f.rotationalCm << 7., 6., 4.;
        for (int a = 0; a < 3; ++a) {
            f.coriolis[a].setZero(3, 3);
            f.coriolis[a](a,(a+1)%3) = .4;
            f.coriolis[a]((a+1)%3,a) = -.4;
        }
        f.dipole1.setIdentity(3, 3);
        f.dipole2.setZero(3, 9);
        f.dipole3.setZero(3, 27);
        f.dipole2(1,1) = f.dipole2(1,3) = .23;
        f.dipole3(0,0) = .7;
        return f;
    }

    // Vary the number of modes independently of the product-space dimension.
    // Use symmetric mixed cubic and quartic derivatives, including couplings
    // between different modes, and noncommensurate harmonic frequencies.
    inline HartreeFock::AnharmonicField mixedModes(int n)
    {
        HartreeFock::AnharmonicField f;
        f.frequenciesCm.resize(n);
        f.cubicCm.setZero(n,n*n);
        f.quarticCm.setZero(n*n,n*n);
        f.dipole1.setZero(3,n);
        f.dipole2.setZero(3,n*n);
        f.dipole3.setZero(3,n*n*n);
        for (int i=0; i<n; ++i) {
            f.modes.push_back(i);
            f.frequenciesCm[i] = 612. + 167.3*i + 8.7*i*i;
            f.dipole1(i%3,i) = 1.;
            for (int j=0; j<n; ++j) {
                f.dipole2((i+j)%3,i*n+j) = .1;
                for (int k=0; k<n; ++k) {
                    f.cubicCm(i,j*n+k) = i==j && j==k ? 83. : 12./(1.+i+j+k);
                    for (int l=0; l<n; ++l)
                        if ((i==j && k==l) || (i==k && j==l) || (i==l && j==k))
                            f.quarticCm(i*n+j,k*n+l) = i==j && j==k ? 42. : 4.;
                }
            }
        }
        return f;
    }

    inline void vibrational(const std::string& kind, int size, int roots,
                            Spectral::CISAlgorithm algorithm)
    {
        using namespace HartreeFock;
        if (kind == "vci" || kind == "vci4" || kind == "vci6" || kind == "vci8") {
            const auto field = kind == "vci" ? coupledModes() : mixedModes(kind.back()-'0');
            AnharmonicOptions options;
            options.method = AnharmonicMethod::VCI;
            options.basisQuanta = size;
            options.maxQuanta = 3;
            options.maxStates = roots;
            options.algorithm = algorithm;
            const auto spectrum = measure([&] { return AnharmonicInfrared(field, options, 1250.); });
            Eigen::VectorXd levels(spectrum.levels.size());
            for (Eigen::Index i = 0; i < levels.size(); ++i)
                levels[i] = spectrum.levels[i].energyCm / Spectral::wavenumberPerHartree;
            result(int(spectrum.basis.rows()), spectrum.algorithm, levels);
            return;
        }

        if (kind != "dvr" && kind != "ir" && kind != "fit" && kind != "symmetric" && kind != "heavy")
            throw std::invalid_argument("Unknown vibrational benchmark.");
        if (size < 3 || size > maxRadialGridPoints - 2)
            throw std::invalid_argument("Invalid number of interior DVR points.");
        // Asymmetric rotating well from radialTests in VibrationTests.cpp.
        // The two boundary points are outside the Hamiltonian.
        const double mass = kind == "heavy" ? 16000. : 1000.;
        DiatomicCurve curve;
        curve.radiiBohr = Eigen::VectorXd::LinSpaced(size + 2, 1., 7.);
        curve.permanentDipole = curve.radiiBohr.array() - 4.;
        const auto x = curve.permanentDipole.array();
        const bool symmetric = kind == "symmetric";
        curve.lowerHartree = .05 * x.square() + (symmetric ? 0. : .004) * x.cube() - 3.;
        if (kind == "fit") {
            const auto fit = measure([&] { return FitRadialConstants(curve,mass,roots,5,nullptr,algorithm); });
            Eigen::VectorXd levels(roots);
            for (int i=0; i<roots; ++i)
                levels[i]=fit.levels.at(i).termCm(5)/Spectral::wavenumberPerHartree;
            result(size,fit.algorithm,levels);
        } else if (kind != "ir") {
            const auto levels = measure([&] {
                return SolveRadial(curve.radiiBohr, curve.lowerHartree, mass, roots, symmetric ? 0 : 7,
                                   nullptr, 1.e-6, algorithm);
            });
            result(size, levels.algorithm, levels.energiesHartree);
        } else {
            // Exercise the warm starts, cutoff probes and fit used in radial IR.
            RadialDiagnostics diagnostics;
            RadialFit fit;
            const auto lines = measure([&] {
                return RadialInfrared(curve, mass, roots, 2, 5, 1250., nullptr, 1., 1.,
                                      &diagnostics, &fit, algorithm);
            });
            if (!diagnostics.jCheckComplete || !diagnostics.levelCheckComplete ||
                !diagnostics.secondLevelWeight)
                throw std::runtime_error("Incomplete radial cutoff probes.");
            Eigen::VectorXd energies(lines.size());
            for (Eigen::Index i = 0; i < energies.size(); ++i)
                energies[i] = lines[i].energyHartree;
            std::sort(energies.data(), energies.data() + energies.size());
            result(size, diagnostics.algorithm, energies);
        }
    }
}
