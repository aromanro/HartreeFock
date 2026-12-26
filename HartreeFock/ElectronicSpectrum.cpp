#include "ElectronicSpectrum.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace Spectral {

	namespace {
		// x = scale * E for linear units, or scale / E for vacuum wavelength.
		double axisScale(SpectrumUnit unit)
		{
			switch (unit)
			{
			case SpectrumUnit::ElectronVolt: return 1.;
			case SpectrumUnit::Nanometer: return wavelengthNmHartree * Hartree;
			case SpectrumUnit::InverseCentimeter: return wavenumberPerHartree / Hartree;
			case SpectrumUnit::Terahertz: return wavenumberPerHartree * 0.0299792458 / Hartree;
			case SpectrumUnit::HartreeEnergy: return 1. / Hartree;
			default: throw std::invalid_argument("Unknown spectrum unit");
			}
		}

		SpectrumRange wavelengthRange(SpectrumRange range)
		{
			const double hc = axisScale(SpectrumUnit::Nanometer);
			return { range.upper == 0. ? 0. : hc / range.upper, range.lower == 0. ? 0. : hc / range.lower };
		}
	}

	SpectrumRange SpectrumRange::fromEV(SpectrumUnit unit) const
	{
		if (unit == SpectrumUnit::Nanometer) return wavelengthRange(*this);
		const double scale = axisScale(unit);
		return { lower * scale, upper * scale };
	}

	SpectrumRange SpectrumRange::toEV(SpectrumUnit unit) const
	{
		if (unit == SpectrumUnit::Nanometer) return wavelengthRange(*this);
		const double scale = axisScale(unit);
		return { lower / scale, upper / scale };
	}

	std::vector<std::pair<double, double>> ElectronicSpectrum::sampleAbsorptionEV(
		double maxEV, const std::atomic_bool* cancel) const
	{
		if (lineShape == LineShape::Stick)
			throw std::logic_error("A continuous absorption profile is required");
		return absorptionPlot(SpectrumUnit::ElectronVolt, { 0., maxEV }, cancel).points;
	}

	AbsorptionPlot ElectronicSpectrum::absorptionPlot(SpectrumUnit unit, SpectrumRange windowEV,
		const std::atomic_bool* cancel) const
	{
		const bool sticks = lineShape == LineShape::Stick;
		const bool wavelength = unit == SpectrumUnit::Nanometer;
		const double scale = axisScale(unit);
		const double width = sticks ? 0. : fwhmHartree * Hartree;
		auto [minEV, maxEV] = windowEV;
		if (!sticks && lineShape != LineShape::Gaussian && lineShape != LineShape::Lorentzian)
			throw std::invalid_argument("Unknown spectrum line shape");
		if ((!sticks && (!std::isnormal(width) || width <= 0.)) ||
			!std::isfinite(minEV) || minEV < 0. || !std::isfinite(maxEV) ||
			(maxEV != 0. && maxEV <= minEV))
			throw std::invalid_argument("Invalid absorption width or energy range");

		// Keep the full set of transitions for density evaluation, including off-screen tails.
		// Sum degenerate stick weights before applying the visibility threshold.
		AbsorptionPlot plot;
		plot.unit = unit;
		double firstEV = 0., lastEV = 0., firstBright = 0., lastBright = 0.;
		for (std::size_t i = 0; i < transitions.size(); )
		{
			if (cancel && *cancel) throw std::runtime_error("Absorption sampling cancelled");
			const auto& t = transitions[i];
			const double ev = t.getEnergyEV();
			double weight = getAbsorptionWeight(transitions[i++]);
			if (sticks)
				while (i < transitions.size() && std::abs(transitions[i].energy - t.energy) < 1e-8)
					weight += getAbsorptionWeight(transitions[i++]);

			if (weight <= 0. || ev <= 0.) continue;
			if (!firstEV || ev < firstEV) firstEV = ev;
			lastEV = (std::max)(lastEV, ev);
			if (weight <= 1e-12) continue;
			if (!firstBright || ev < firstBright) firstBright = ev;
			lastBright = (std::max)(lastBright, ev);
			if (sticks && ev >= minEV && (maxEV == 0. || ev <= maxEV))
				plot.points.emplace_back(wavelength ? scale / ev : ev * scale, weight);
		}

		if (lastBright > 0.)
		{
			firstEV = firstBright;
			lastEV = lastBright;
		}
		if (maxEV == 0.)
		{
			const double last = (std::max)(minEV, lastEV);
			maxEV = last > 0. ? last + (std::max)(0.06 * last, 5. * width) : 1.;
		}
		// Zero photon energy is at infinite wavelength. Fit a finite window around the lines.
		if (wavelength && minEV == 0.)
		{
			const double first = firstEV > 0. ? (std::min)(firstEV, maxEV) : maxEV;
			minEV = (std::max)(0.5 * first, first - (std::max)(0.06 * first, 5. * width));
		}
		plot.range = SpectrumRange{ minEV, maxEV }.fromEV(unit);
		if (!std::isfinite(maxEV) || !std::isfinite(plot.range.upper) ||
			plot.range.upper <= plot.range.lower || (wavelength && minEV <= 0.))
			throw std::invalid_argument("Absorption window is outside the numeric range");
		if (sticks || lastEV == 0.)
		{
			std::sort(plot.points.begin(), plot.points.end());
			return plot;
		}

		// Sample in energy to resolve narrow lines. For a wide wavelength span also
		// sample uniformly in nm to avoid long chords at the low-energy end.
		constexpr int intervals = 2048;
		const double step = (maxEV - minEV) / intervals;
		if (step <= 0.) throw std::invalid_argument("Absorption window is too small");
		std::vector<double> grid{ minEV, maxEV };
		grid.reserve(intervals + 1);
		for (int i = 1; i < intervals; ++i)
		{
			grid.push_back(minEV + i * step);
			if (wavelength && maxEV > 2. * minEV)
			{
				const double fraction = static_cast<double>(i) / intervals;
				const double nm = plot.range.lower + fraction * (plot.range.upper - plot.range.lower);
				grid.push_back(scale / nm);
			}
		}

		for (const auto& t : transitions)
		{
			if (cancel && *cancel)
				throw std::runtime_error("Absorption sampling cancelled");
			if (getAbsorptionWeight(t) <= 0.) continue;
			const double center = t.getEnergyEV();
			auto add = [&](double energy)
			{
				if (energy > minEV && energy < maxEV) grid.push_back(energy);
			};
			add(center);
			add(center - width / 2.);
			add(center + width / 2.);

			if (step <= width / 16. || center > maxEV + 16. * step || center < minEV - 16. * step) continue;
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

		plot.points.reserve(grid.size());
		for (double ev : grid)
		{
			if (cancel && *cancel) throw std::runtime_error("Absorption sampling cancelled");
			const double x = wavelength ? scale / ev : ev * scale;
			// Adjacent energies from the two grids can round to the same wavelength.
			if (!plot.points.empty() && plot.points.back().first == x) continue;
			// Preserve df: multiply df/dE by |dE/dx|. In nm this is hc / lambda^2.
			const double perEV = getAbsorptionDensity(ev / Hartree) / Hartree;
			const double density = perEV * (wavelength ? ev / x : 1. / scale);
			if (!std::isfinite(density))
				throw std::runtime_error("Non-finite absorption density");
			plot.points.emplace_back(x, density);
		}
		if (wavelength) std::reverse(plot.points.begin(), plot.points.end());
		return plot;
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
