#pragma once

#include <cmath>
#include <limits>

// The scan setting counts intervals. Include both endpoints except R = 0,
// where the nuclei coincide. Use the same grid for every worker.
struct BondLengthScan
{
	double minimum;
	double maximum;
	int intervals;

	static constexpr int maxIntervals = 1000;

	static bool ValidRange(double low, double high)
	{
		return low >= 0. && low < high && std::isfinite(high);
	}

	double Step() const { return (maximum - minimum) / intervals; }

	bool IsValid() const
	{
		return ValidRange(minimum, maximum) && intervals > 0 && intervals <= maxIntervals
			&& Step() > maximum * std::numeric_limits<double>::epsilon();
	}

	int FirstIndex() const { return minimum == 0. ? 1 : 0; }
	int Count() const { return intervals + 1 - FirstIndex(); }

	// Worker i covers [Boundary(i), Boundary(i + 1)).
	int Boundary(int i, int workers) const { return FirstIndex() + i * Count() / workers; }

	double Distance(int index) const
	{
		return index == intervals ? maximum : minimum + index * Step();
	}
};
