#include "stdafx.h"
#include "BoysFunctions.h"

#include "MathUtils.h"
#include "BoysFunction.h"
#include <stdexcept>

namespace GaussianIntegrals {


	void BoysFunctions::GenerateBoysFunctions(int maxM, double T)
	{
		if (maxM < 0 || !std::isfinite(T) || T < 0.)
			throw std::invalid_argument("Invalid Boys function order or argument");
		functions.resize(maxM + 1ULL);

		BoysFunction boysFunction;
		const double tail = std::exp(-T);
		// Use a downward recurrence for small arguments. When exp(-T)
		// approaches underflow, compute all orders through floor(T) from
		// F0 so an underflowed top seed cannot erase lower orders.
		const int upward = T >= maxM + 1. ? maxM : T >= 700. ? int(T) : -1;
		if (upward >= 0) {
			functions[0] = boysFunction(0, T);
			for (int m = 0; m < upward; ++m)
				functions[m + 1] = ((m + .5) * functions[m] - .5 * tail) / T;
		}
		if (upward < maxM) {
			functions[maxM] = boysFunction(maxM, T);
			for (int m = maxM - 1; m > upward; --m)
				functions[m] = (T * functions[m + 1] + .5 * tail) / (m + .5);
		}
	}


}
