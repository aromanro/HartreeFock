#include "ElectronicSpectrum.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"

#include <algorithm>
#include <array>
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

		// A resolved band can contain hundreds of thousands of transitions.
		// Cache the moments of intervals in sorted line order. Evaluate tight
		// intervals by Taylor expansion and everything else by subdivision or
		// direct summation. No oscillator-strength cutoff is needed.
		class LineDensity {
			using Shape = ElectronicSpectrum::LineShape;
			struct Interval {
				std::size_t begin, end, left = 0, right = 0;
				double center = 0., radius = 0.;
				std::array<double,18> moments{};
			};
			const std::vector<WeightedLine>& lines;
			const ElectronicSpectrum& profile;
			const std::atomic_bool* cancel;
			std::vector<Interval> tree;

			std::size_t build(std::size_t begin, std::size_t end)
			{
				if (cancel && *cancel) throw std::runtime_error("Spectrum sampling cancelled");
				const auto index = tree.size();
				tree.push_back({begin,end});
				if (end-begin <= 32) return index;
				const auto mid = begin + (end-begin)/2;
				const auto left = build(begin,mid), right = build(mid,end);
				auto& node = tree[index];
				node.left = left;
				node.right = right;
				node.center = .5 * (lines[begin].energyHartree + lines[end-1].energyHartree);
				node.radius = (std::max)(node.center-lines[begin].energyHartree,lines[end-1].energyHartree-node.center);
				for (auto i = begin; i < end; ++i) {
					const double t = node.radius ? (lines[i].energyHartree - node.center)/node.radius : 0.;
					double term = lines[i].weight;
					for (auto& m : node.moments) {
						m += term;
						term *= t;
					}
				}
				return index;
			}

			double sum(double energy, std::size_t index) const
			{
				const auto& node = tree[index];
				const double width = profile.fwhmHartree;
				const bool gaussian = profile.lineShape == Shape::Gaussian;
				if (gaussian && (lines[node.begin].energyHartree - energy > 17.*width ||
					energy - lines[node.end-1].energyHartree > 17.*width)) return 0.; // exp2 underflow
				if (!node.left) {
					double s = 0.;
					for (auto i = node.begin; i < node.end; ++i)
						s += lines[i].weight * profile.getLineProfile(energy-lines[i].energyHartree);
					return s;
				}
				const double x = 2.*(energy-node.center)/width, r = 2.*node.radius/width;
				const auto& m = node.moments;
				// For t in [-1,1], expand the ratio profile(x-rt)/profile(x).
				// Gaussian: exp(a*t + b*t^2/2). Lorentzian: 1/(1-a*t-b*t^2).
				// The radius bounds keep the first omitted term near roundoff.
				const double z = gaussian ? std::log(2.) : 1./(1.+x*x);
				const double a = 2.*x*r*z;
				if (gaussian ? (r <= .125 && std::abs(a) <= .75) : (r*r*z <= 1./64.)) {
					const double b = -(gaussian ? 2. : 1.) * r*r*z;
					double u = 1., v = a, total = m[0] + a*m[1];
					for (std::size_t k = 2; k < m.size(); ++k) {
						const double next = (a*v+b*u)/(gaussian ? double(k) : 1.);
						total += next*m[k];
						u = v;
						v = next;
					}
					return total * profile.getLineProfile(energy-node.center);
				}
				return sum(energy,node.left) + sum(energy,node.right);
			}

		public:
			LineDensity(const std::vector<WeightedLine>& input, const ElectronicSpectrum& p,
				const std::atomic_bool* stop) : lines(input), profile(p), cancel(stop)
			{
				if (input.size() > 512) build(0,input.size());
			}

			double operator()(double energy) const
			{
				if (!tree.empty()) return sum(energy,0);
				double s = 0.;
				for (const auto& t : lines) s += t.weight * profile.getLineProfile(energy-t.energyHartree);
				return s;
			}
		};

		// Shared density sampler for display and the matched grid used for
		// Stokes maxima. The input lines must be in increasing energy order.
		void sampleProfile(AbsorptionPlot& plot, const std::vector<WeightedLine>& lines,
			ElectronicSpectrum::LineShape shape, double width, const std::vector<double>& gridEV,
			const std::atomic_bool* cancel)
		{
			plot.points.reserve(gridEV.size());
			const double scale = axisScale(plot.unit);
			const bool wavelength = plot.unit == SpectrumUnit::Nanometer;
			ElectronicSpectrum profile;
			profile.lineShape = shape;
			profile.fwhmHartree = width;
			const LineDensity lineDensity(lines,profile,cancel);
			for (double ev : gridEV)
			{
				if (cancel && *cancel) throw std::runtime_error("Spectrum sampling cancelled");
				const double x = wavelength ? scale / ev : ev * scale;
				// Adjacent energies from the two grids can round to the same wavelength.
				if (!plot.points.empty() && plot.points.back().first == x) continue;
				// Preserve df: multiply df/dE by |dE/dx|. In nm this is hc / lambda^2.
				const double perEV = lineDensity(ev / Hartree) / Hartree;
				const double density = perEV * (wavelength ? ev / x : 1. / scale);
				if (!std::isfinite(density))
					throw std::runtime_error("Non-finite absorption density");
				plot.points.emplace_back(x, density);
			}
			if (wavelength) std::reverse(plot.points.begin(), plot.points.end());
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

	static AbsorptionPlot sampleLinesImpl(std::vector<WeightedLine> lines, SpectrumUnit unit,
		ElectronicSpectrum::LineShape lineShape, double fwhmHartree, SpectrumRange windowEV,
		const std::atomic_bool* cancel, double groupingHartree, double visibility, bool fitDarkStates);

	AbsorptionPlot ElectronicSpectrum::absorptionPlot(SpectrumUnit unit, SpectrumRange windowEV,
		const std::atomic_bool* cancel) const
	{
		std::vector<WeightedLine> lines;
		lines.reserve(transitions.size());
		bool excluded = false;
		for (const auto& t : transitions)
		{
			lines.push_back({ t.energy, getAbsorptionWeight(t) });
			excluded = excluded || t.hasNegativeEOMStrength();
		}
		return sampleLinesImpl(std::move(lines), unit, lineShape, fwhmHartree, windowEV, cancel, 1.e-8, 1.e-12, excluded);
	}

	AbsorptionPlot SampleLines(std::vector<WeightedLine> lines, SpectrumUnit unit,
		ElectronicSpectrum::LineShape lineShape, double fwhmHartree, SpectrumRange windowEV,
		const std::atomic_bool* cancel, double groupingHartree, double visibility)
	{
		return sampleLinesImpl(std::move(lines), unit, lineShape, fwhmHartree, windowEV, cancel, groupingHartree, visibility, false);
	}

	static AbsorptionPlot sampleLinesImpl(std::vector<WeightedLine> lines, SpectrumUnit unit,
		ElectronicSpectrum::LineShape lineShape, double fwhmHartree, SpectrumRange windowEV,
		const std::atomic_bool* cancel, double groupingHartree, double visibility, bool fitDarkStates)
	{
		using LineShape = ElectronicSpectrum::LineShape;
		if (cancel && *cancel) throw std::runtime_error("Spectrum sampling cancelled");
		if (!(groupingHartree >= 0. && visibility >= 0.) ||
			!std::isfinite(groupingHartree) || !std::isfinite(visibility))
			throw std::invalid_argument("Invalid spectrum display thresholds");
		SpectrumRange stateRange;
		for (const auto& line : lines)
		{
			if (!std::isfinite(line.energyHartree * Hartree) || !std::isfinite(line.weight))
				throw std::invalid_argument("Non-finite spectrum line");
			if (fitDarkStates && line.energyHartree > 0.)
			{
				const double ev = line.energyHartree * Hartree;
				if (!stateRange.lower || ev < stateRange.lower) stateRange.lower = ev;
				stateRange.upper = (std::max)(stateRange.upper, ev);
			}
		}
		// All observables here use positive photon energy. Without this
		// filter a zero-gap line could contaminate only the broadened plot
		// or absorb a nearby positive stick during degeneracy grouping.
		lines.erase(std::remove_if(lines.begin(), lines.end(), [](const auto& line) {
			return line.energyHartree <= 0. || line.weight == 0.;
		}), lines.end());
		std::stable_sort(lines.begin(), lines.end(), [](const auto& a, const auto& b) {
			return a.energyHartree < b.energyHartree;
		});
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
		for (std::size_t i = 0; i < lines.size(); )
		{
			if (cancel && *cancel) throw std::runtime_error("Absorption sampling cancelled");
			const auto& t = lines[i];
			const double ev = t.energyHartree * Hartree;
			double weight = lines[i++].weight;
			if (sticks)
				while (i < lines.size() && (lines[i].energyHartree == t.energyHartree ||
					lines[i].energyHartree - t.energyHartree < groupingHartree))
					weight += lines[i++].weight;

			if (!std::isfinite(weight)) throw std::runtime_error("Non-finite combined line weight");
			if (weight <= 0. || ev <= 0.) continue;
			if (!firstEV || ev < firstEV) firstEV = ev;
			lastEV = (std::max)(lastEV, ev);
			if (weight <= visibility) continue;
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
		// Decide whether a warned spectrum has any visible sticks only
		// after grouping. Even a very weak line still contributes to a profile.
		else if (stateRange.upper && (sticks || !lastEV))
		{
			if (!maxEV) maxEV = 1.06 * (std::max)(minEV, stateRange.upper);
			if (wavelength && !minEV) minEV = .94 * (std::min)(maxEV, stateRange.lower);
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

		// In a dense rotational band one flank grid can resolve many
		// neighbouring lines. This only thins sample positions, never weights.
		const bool dense = lines.size() > 512;
		// Sparse spectra often span thousands of linewidths. Resolve the
		// Lorentzian wings sufficiently for trapezoidal area measurements.
		const bool sparse = lines.size() <= 64;
		const int subdivisions = sparse ? 96 : 16;
		const int flank = sparse ? 4 : 2;
		const double reach = (sparse ? 128. : 16.) * step;
		const double growth = sparse ? 1.005 : 1.125;
		double previousCenter = -width;
		for (const auto& t : lines)
		{
			if (cancel && *cancel)
				throw std::runtime_error("Absorption sampling cancelled");
			if (t.weight <= 0.) continue;
			const double center = t.energyHartree * Hartree;
			if (dense && center - previousCenter < width / 8.) continue;
			previousCenter = center;
			auto add = [&](double energy)
			{
				if (energy > minEV && energy < maxEV) grid.push_back(energy);
			};
			add(center);
			add(center - width / 2.);
			add(center + width / 2.);

			if (step <= width / subdivisions || center > maxEV + reach || center < minEV - reach) continue;
			// Include both flanks, then widen the spacing towards the tails.
			for (int k = 1; k <= flank*subdivisions; ++k)
			{
				add(center - k * width / subdivisions);
				add(center + k * width / subdivisions);
			}
			if (sparse && lineShape == LineShape::Gaussian) continue;
			for (double d = flank * width; d < reach; d *= growth)
			{
				add(center - d);
				add(center + d);
			}
		}

		std::sort(grid.begin(), grid.end());
		grid.erase(std::unique(grid.begin(), grid.end()), grid.end());
		if (dense) {
			const double spacing = (std::min)(width / 64., step / 4.);
			std::size_t keep = 1;
			for (std::size_t i = 1; i < grid.size(); ++i)
				if (grid[i] - grid[keep-1] >= spacing || i+1 == grid.size())
					grid[keep++] = grid[i];
			grid.resize(keep);
		}

		sampleProfile(plot,lines,lineShape,fwhmHartree,grid,cancel);
		return plot;
	}

	namespace {
		struct Peak {
			double cm = 0., height = 0., runnerUp = 0.;
		};

		// Adjacent intervals can be far apart. Interpolate only inside
		// each uniform interval and keep the strongest competing maximum.
		using Regions = std::vector<std::pair<std::size_t,std::size_t>>;
		Peak strongest(const AbsorptionPlot& profile, const Regions& regions, std::size_t stride)
		{
			Peak peak;
			const auto& p = profile.points;
			for (const auto& [first,last] : regions) {
				for (auto i = first+stride; i+stride <= last; i += stride) {
					const double left = p[i-stride].second, right = p[i+stride].second;
					const auto [x,y] = p[i];
					if (y < left || y <= right || y <= 0.) continue;
					// Vertex of the interpolating parabola, in grid steps.
					const double offset = .5*(right-left)/((y-left)+(y-right));
					const double height = y+.25*offset*(right-left);
					if (height > peak.height) {
						peak.runnerUp = peak.height;
						peak.cm = x + offset*(p[i+stride].first-x);
						peak.height = height;
					} else peak.runnerUp = (std::max)(peak.runnerUp,height);
				}
			}
			return peak;
		}
	}

	BandMaxima CompareBands(const std::vector<WeightedLine>& absorption,
		const std::vector<WeightedLine>& emission, ElectronicSpectrum::LineShape shape,
		double widthCm, SpectrumRange windowEV, const std::atomic_bool* cancel)
	{
		using Shape = ElectronicSpectrum::LineShape;
		BandMaxima result;
		auto unavailable = [&](const char* reason) {
			result.diagnostic = reason;
			return result;
		};
		if (cancel && *cancel) throw std::runtime_error("Band comparison cancelled");
		if (shape == Shape::Stick)
			return unavailable("Choose Gaussian or Lorentzian broadening to compare band maxima.");
		const double width = widthCm / wavenumberPerHartree;
		if ((shape != Shape::Gaussian && shape != Shape::Lorentzian) ||
			!(width > 0. && std::isnormal(width)) || !std::isfinite(windowEV.lower) ||
			!std::isfinite(windowEV.upper) || windowEV.lower < 0. ||
			(windowEV.upper != 0. && windowEV.upper <= windowEV.lower))
			throw std::invalid_argument("Invalid profile, width or window for band comparison.");

		std::vector<double> centers;
		auto prepare = [&](const std::vector<WeightedLine>& input) {
			std::vector<WeightedLine> lines;
			for (const auto& line : input) {
				const auto cm = line.energyHartree*wavenumberPerHartree;
				if (!std::isfinite(cm) || !std::isfinite(line.weight) || line.weight < 0.)
					throw std::invalid_argument("Expected finite band energies and nonnegative weights.");
				if (cm <= 0. || !line.weight) continue;
				lines.push_back(line);
				centers.push_back(cm);
			}
			std::sort(lines.begin(),lines.end(),[](const auto& a,const auto& b) {
				return a.energyHartree < b.energyHartree;
			});
			return lines;
		};
		const auto up = prepare(absorption), down = prepare(emission);
		if (up.empty() || down.empty()) return unavailable("A band is dark or has no retained transitions.");

		// A positive sum of line profiles cannot have a maximum where
		// all terms have positive curvature. Beyond one FWHM from every
		// center both profiles are convex. Omit those gaps in the common
		// grid but retain every line (including distant wings) in the sum.
		std::sort(centers.begin(),centers.end());
		std::vector<double> gridEV;
		Regions regions;
		constexpr std::size_t maxSamples = 2000000;
		for (std::size_t i = 0; i < centers.size();) {
			if (cancel && *cancel) throw std::runtime_error("Band comparison cancelled");
			const double start = centers[i]-widthCm;
			double end = centers[i++]+widthCm;
			while (i < centers.size() && centers[i]-widthCm <= end)
				end = centers[i++]+widthCm;
			const double steps = 2.*std::ceil(8.*(end-start)/widthCm);
			if (!(steps >= 4. && steps < maxSamples-gridEV.size()))
				return unavailable("Peak grid exceeds resolution limits. Increase FWHM or reduce the cutoff.");
			const auto n = static_cast<std::size_t>(steps);
			regions.emplace_back(gridEV.size(),gridEV.size()+n);
			for (std::size_t k = 0; k <= n; ++k)
				gridEV.push_back((start+(end-start)*(double(k)/n))*(Hartree/wavenumberPerHartree));
		}

		auto measure = [&](const auto& lines,double& position) {
			AbsorptionPlot plot;
			plot.unit = SpectrumUnit::InverseCentimeter;
			sampleProfile(plot,lines,shape,width,gridEV,cancel);
			if (plot.points.size() != gridEV.size()) return "Peak spacing is below floating point resolution.";
			const auto fine = strongest(plot,regions,1), coarse = strongest(plot,regions,2);
			if (!fine.height || !coarse.height) return "A band is numerically dark or unresolved.";
			position = fine.cm;
			result.gridErrorCm = (std::max)(result.gridErrorCm,std::abs(fine.cm-coarse.cm));
			if (fine.runnerUp >= .999*fine.height) return "Ambiguous band maximum: competing peaks within 0.1%.";
			if (result.gridErrorCm > .005*widthCm) return "Band maximum is unstable under grid refinement.";
			const auto range = windowEV.fromEV(SpectrumUnit::InverseCentimeter);
			if (position <= range.lower || (range.upper && position >= range.upper))
				return "A band maximum is clipped by the selected window.";
			return "";
		};
		if (auto reason = measure(up,result.absorptionCm); *reason) return unavailable(reason);
		if (auto reason = measure(down,result.emissionCm); *reason) return unavailable(reason);
		result.shiftCm = result.absorptionCm - result.emissionCm;
		return result;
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
