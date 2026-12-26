#include "ElectronicSpectrum.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace Spectral {

	// Use a uniform background grid and refine around narrow lines. The energy
	// window clips the curve, so lines centered outside it still contribute.
	std::vector<std::pair<double, double>> ElectronicSpectrum::sampleAbsorptionEV(
		double maxEV, const std::atomic_bool* cancel) const
	{
		if (lineShape != LineShape::Gaussian && lineShape != LineShape::Lorentzian)
			throw std::logic_error("A continuous absorption profile is required");

		const double width = fwhmHartree * Hartree;
		if (!std::isnormal(width) || width <= 0. || !std::isfinite(maxEV) || maxEV < 0.)
			throw std::invalid_argument("Invalid absorption width or energy range");

		// Match the stick chart's automatic range without discarding weak lines.
		double lastEV = 0., lastBrightEV = 0.;
		for (const auto& t : transitions)
		{
			const double weight = getAbsorptionWeight(t);
			if (weight > 0.) lastEV = (std::max)(lastEV, t.getEnergyEV());
			if (weight > 1e-12) lastBrightEV = (std::max)(lastBrightEV, t.getEnergyEV());
		}
		if (lastBrightEV > 0.) lastEV = lastBrightEV;

		if (lastEV == 0.) return {};
		if (maxEV == 0.)
			maxEV = lastEV + (std::max)(0.06 * lastEV, 5. * width);

		constexpr int intervals = 2048;
		const double step = maxEV / intervals;
		if (!std::isfinite(maxEV) || step <= 0.)
			throw std::invalid_argument("Absorption window is outside the numeric range");
		std::vector<double> grid;
		grid.reserve(intervals + 1);
		for (int i = 0; i <= intervals; ++i)
			grid.push_back(i * step);

		for (const auto& t : transitions)
		{
			if (cancel && *cancel)
				throw std::runtime_error("Absorption sampling cancelled");
			if (getAbsorptionWeight(t) <= 0.) continue;
			const double center = t.getEnergyEV();
			auto add = [&](double energy)
			{
				if (energy > 0. && energy < maxEV) grid.push_back(energy);
			};
			add(center);
			add(center - width / 2.);
			add(center + width / 2.);

			if (step <= width / 16. || center > maxEV + 16. * step) continue;
			// Include both flanks, then widen the spacing towards the tails.
			for (int k = 1; k <= 32; ++k)
			{
				add(center - k * width / 16.);
				add(center + k * width / 16.);
			}
			for (double d = 2. * width; d < 16. * step; d *= 1.125)
			{
				add(center - d);
				add(center + d);
			}
		}

		std::sort(grid.begin(), grid.end());
		grid.erase(std::unique(grid.begin(), grid.end()), grid.end());

		std::vector<std::pair<double, double>> curve;
		curve.reserve(grid.size());
		for (double ev : grid)
		{
			if (cancel && *cancel)
				throw std::runtime_error("Absorption sampling cancelled");
			// A density per hartree must be divided by the eV per hartree.
			const double density = getAbsorptionDensity(ev / Hartree) / Hartree;
			if (!std::isfinite(density))
				throw std::runtime_error("Non-finite absorption density");
			curve.emplace_back(ev, density);
		}
		return curve;
	}

	SpectrumReference ElectronicSpectrum::captureReference(const HartreeFock::HartreeFockAlgorithm& hf)
	{
		const auto* mol = hf.integralsRepository.getMolecule();

		if (!mol || !hf.converged || hf.terminate || !std::isfinite(hf.GetTotalEnergy()) || hf.numberOfOrbitals <= 0)
			throw std::invalid_argument("Invalid HF reference");

		SpectrumReference ref;

		ref.energyHartree = hf.GetTotalEnergy();

		for (const auto& atom : mol->atoms)
			ref.geometry.push_back({ atom.Z, atom.position });

		const auto n = static_cast<std::size_t>(hf.numberOfOrbitals);

		auto copyMask = [n](std::vector<bool> mask, unsigned int expected)
			{
				if (mask.size() > n || std::count(mask.begin(), mask.end(), true) != expected)
					throw std::invalid_argument("Invalid occupation mask");

				mask.resize(n, false);

				return mask;
			};

		if (auto* r = dynamic_cast<const HartreeFock::RestrictedHartreeFock*>(&hf))
		{
			ref.type = SpectrumReference::Type::RHF;

			ref.occupiedAlpha = copyMask(r->occupied, r->nrOccupiedLevels);
			ref.occupiedBeta = ref.occupiedAlpha;
		}
		else if (auto* u = dynamic_cast<const HartreeFock::UnrestrictedHartreeFock*>(&hf))
		{
			ref.type = SpectrumReference::Type::UHF;

			ref.occupiedAlpha = copyMask(u->occupiedPlus, u->nrOccupiedLevelsPlus);
			ref.occupiedBeta = copyMask(u->occupiedMinus, u->nrOccupiedLevelsMinus);
		}
		else
			throw std::invalid_argument("Unsupported HF solver");

		return ref;
	}

}
