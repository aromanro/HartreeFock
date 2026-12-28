#pragma once

#include "Constants.h"
#include "Vector3D.h"
#include <optional>

namespace Spectral {

	constexpr double wavelengthNmHartree = 45.56335252913;
	constexpr double wavenumberPerHartree = 219474.63136314;

	class ElectronicTransition {
	public:
		double getEnergyEV() const { return energy * Hartree; } // in eV
	
		double getWavelengthNm() const { return (energy > 0.) ? (wavelengthNmHartree / energy) : 0.; } // in nm
	
		double getEinsteinA() const { 
			constexpr double einsteinPrefactor = 3.213001165e10; // 2 / (c^3 * tau_0) in s^-1

			return einsteinPrefactor * energy * energy * getOscillatorStrength();
		}

		double getDipoleStrength() const
		{
			return transitionDipole * (reverseTransitionDipole ? *reverseTransitionDipole : transitionDipole);
		}

		double getOscillatorStrength() const
		{
			return energy > 0. ?
				(2.0 / 3.0) * energy * getDipoleStrength() : 0.;
		}

		double getWavenumberCmInv() const
		{
			return energy * wavenumberPerHartree;
		}

		double energy = 0.; // in Hartree
		Vector3D<double> transitionDipole; // in atomic units - e * a0
		unsigned int lowerState = 0;
		unsigned int upperState = 1;
		// In non-Hermitian EOM theory the two transition moments are independent.
		std::optional<Vector3D<double>> reverseTransitionDipole;
	};

}
