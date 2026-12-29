#pragma once

#include "Constants.h"
#include "Vector3D.h"
#include <cmath>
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

			const double strength = getOscillatorStrength();
			return strength == 0. ? 0. : einsteinPrefactor * energy * energy * strength;
		}

		// EOM uses two independent transition moments. Preserve their signed
		// product for diagnosis, even when it cannot represent an intensity.
		double getSignedDipoleStrength() const
		{
			return transitionDipole * (reverseTransitionDipole ? *reverseTransitionDipole : transitionDipole);
		}

		bool hasNegativeEOMStrength() const
		{
			// Suppress warnings for roundoff on nominally dark lines.
			if (!reverseTransitionDipole) return false;
			const double product = getSignedDipoleStrength();
			return product < -1.e-9 && std::isfinite(energy * product);
		}

		double getSignedOscillatorStrength() const
		{
			return energy > 0. ? (2.0 / 3.0) * energy * getSignedDipoleStrength() : 0.;
		}

		double getDipoleStrength() const
		{
			const double product = getSignedDipoleStrength();
			// Leave nonfinite inputs visible to the spectrum validator.
			return product < 0. && std::isfinite(product) ? 0. : product;
		}

		double getOscillatorStrength() const
		{
			const double strength = getSignedOscillatorStrength();
			return strength < 0. && std::isfinite(strength) ? 0. : strength;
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
		// One-based EOM root before the final triples shift. upperState
		// identifies the line in the final energy ordering.
		unsigned int eomParentRoot = 0;
	};

}
