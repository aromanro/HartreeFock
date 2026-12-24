#include "stdafx.h"

#include "MathUtils.h"

//#define _USE_MATH_DEFINES // for C++
#include <cmath>

#include <algorithm>

#include "GaussianOrbital.h"


namespace Orbitals {

	namespace {
		inline double intPow(double x, unsigned int p) noexcept
		{
			double res = 1.0;
			while (p > 0)
			{
				if (p & 1u) res *= x;
				x *= x;
				p >>= 1u;
			}
			return res;
		}
	}

	double GaussianOrbital::getCoefficient() const noexcept
	{
		return coefficient;
	}

	double GaussianOrbital::getAlpha() const noexcept
	{
		return alpha;
	}

	double GaussianOrbital::getNormalizationFactor() const noexcept
	{
		return pow(2. * alpha / M_PI, 3. / 4.) *
			pow (4. * alpha, angularMomentum.AngularMomentum() / 2.) /
			sqrt(GaussianIntegrals::MathUtils::DoubleFactorial(2 * angularMomentum.l - 1) * GaussianIntegrals::MathUtils::DoubleFactorial(2 * angularMomentum.m - 1) * GaussianIntegrals::MathUtils::DoubleFactorial(2 * angularMomentum.n - 1));
	}

	double GaussianOrbital::operator()(const Vector3D<double>& r) const noexcept
	{
		const Vector3D R(r - center);

		return coeffProdNorm * intPow(R.X, angularMomentum.l) * intPow(R.Y, angularMomentum.m) * intPow(R.Z, angularMomentum.n) * std::exp(-alpha * (R * R));
	}

	Vector3D<double> GaussianOrbital::getGradient(const Vector3D<double>& r) const noexcept
	{
		const Vector3D R(r - center);
		const double pref = coeffProdNorm * std::exp(-alpha * (R * R));
		const double twoAlpha = 2. * alpha;

		const unsigned int l = angularMomentum.l;
		const unsigned int m = angularMomentum.m;
		const unsigned int n = angularMomentum.n;

		const double pRX = intPow(R.X, l);
		const double pRY = intPow(R.Y, m);
		const double pRZ = intPow(R.Z, n);

		const double dRX = (l > 0 ? static_cast<double>(l) * intPow(R.X, l - 1) : 0.0) - twoAlpha * pRX * R.X;
		const double dRY = (m > 0 ? static_cast<double>(m) * intPow(R.Y, m - 1) : 0.0) - twoAlpha * pRY * R.Y;
		const double dRZ = (n > 0 ? static_cast<double>(n) * intPow(R.Z, n - 1) : 0.0) - twoAlpha * pRZ * R.Z;

		return Vector3D<double>(
			pref * dRX * pRY * pRZ,
			pref * pRX * dRY * pRZ,
			pref * pRX * pRY * dRZ);
	}

	double GaussianOrbital::getLaplacian(const Vector3D<double>& r) const noexcept
	{
		const Vector3D R(r - center);
		const double r2 = R * R;
		const double pref = coeffProdNorm * std::exp(-alpha * r2);
		const double twoAlpha = 2. * alpha;

		const unsigned int l = angularMomentum.l;
		const unsigned int m = angularMomentum.m;
		const unsigned int n = angularMomentum.n;

		const double pRX = intPow(R.X, l);
		const double pRY = intPow(R.Y, m);
		const double pRZ = intPow(R.Z, n);

		const double totalL = static_cast<double>(l + m + n);
		double lap = (twoAlpha * twoAlpha * r2 - twoAlpha * (2. * totalL + 3.)) * pRX * pRY * pRZ;

		if (l > 1)
			lap += static_cast<double>(l * (l - 1)) * intPow(R.X, l - 2) * pRY * pRZ;
		if (m > 1)
			lap += static_cast<double>(m * (m - 1)) * pRX * intPow(R.Y, m - 2) * pRZ;
		if (n > 1)
			lap += static_cast<double>(n * (n - 1)) * pRX * pRY * intPow(R.Z, n - 2);

		return pref * lap;
	}

	Vector3D<double> GaussianOrbital::ProductCenter(const GaussianOrbital& other) const noexcept
	{
		return (alpha * center + other.alpha * other.center) / (alpha + other.alpha);
	}


	void GaussianOrbital::Normalize() noexcept
	{
		normalizationFactor = getNormalizationFactor();
		coeffProdNorm = coefficient * normalizationFactor;
	}
}

