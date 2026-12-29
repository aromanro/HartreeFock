#include "stdafx.h"
#include "BoysFunction.h"
#include <limits>


namespace GaussianIntegrals {

	double BoysFunction::operator()(double m, double x) const noexcept
	{
		if (!(m >= 0. && x >= 0.) || !std::isfinite(m))
			return std::numeric_limits<double>::quiet_NaN();
		if (x == 0.) return .5 / (m + .5);
		if (std::isinf(x)) return 0.;
		const double a = m + .5;
		if (x <= a + 1.) {
			// Here m >= x - 1.5, so even the maximum integrand is
			// below half a double subnormal at x >= 746.
			if (x >= 746.) return 0.;
			// Positive series for the scaled lower incomplete gamma function.
			// Cancel x^a analytically, including for nearly coincident centers.
			double term = .5 / a, sum = term;
			for (int k = 1; ; ++k) {
				term *= x / (a + k);
				const double next = sum + term;
				if (next == sum) return std::exp(-x) * sum;
				sum = next;
			}
		}
		// Upward recurrence is stable here. Neither x^(m+1/2) nor
		// Gamma(m+1/2) needs to be representable. Start at the fractional
		// part of m to support the scalar interface's nonintegral orders.
		const double steps = std::floor(m), start = m - steps;
		double result;
		if (start == 0.) {
			const double root = std::sqrt(x);
			result = .5 * std::sqrt(M_PI) * std::erf(root) / root;
		} else {
			double gamma = 0.;
			if (!MathUtils::IncompleteGamma(start + .5, x, gamma))
				return std::numeric_limits<double>::quiet_NaN();
			result = .5 * std::exp(std::log(gamma) - (start + .5) * std::log(x));
		}
		const double tail = std::exp(-x);
		for (int k = 0; k < steps && result > 0.; ++k)
			result = ((k + start + .5) * result - .5 * tail) / x;
		return result;
	}
}
