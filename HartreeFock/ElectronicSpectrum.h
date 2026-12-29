#pragma once


#include "ElectronicTransition.h"

#include <atomic>
#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>
#define _USE_MATH_DEFINES
#include <math.h>
#include <stdexcept>

namespace HartreeFock {
    class HartreeFockAlgorithm;
}

namespace Spectral {

    // Values are stored in the user's spectrum preferences.
    enum class SpectrumUnit { ElectronVolt, Nanometer, InverseCentimeter, Terahertz, HartreeEnergy, Count };

    // Shared solver preference for CIS parents, TDHF, CIS seeds and VCI.
    enum class CISAlgorithm { Automatic, Dense, Davidson };

    // Select positive roots in ascending energy order, including dark states.
    // Zero disables each limit independently. CIS(D) selects the parent CIS roots.
    struct ExcitationLimits {
        int maxStates = 0;
        double cutoffEV = 0.;
        CISAlgorithm cisAlgorithm = CISAlgorithm::Automatic;

        void validate() const
        {
            if (maxStates < 0 || !std::isfinite(cutoffEV) || cutoffEV < 0.)
                throw std::invalid_argument("Excitation limits must be finite and nonnegative");
            if (cisAlgorithm != CISAlgorithm::Automatic && cisAlgorithm != CISAlgorithm::Dense &&
                cisAlgorithm != CISAlgorithm::Davidson)
                throw std::invalid_argument("Unknown excitation solver");
        }

        bool allows(std::size_t alreadySelected, double energyHartree) const
        {
            return (maxStates == 0 || alreadySelected < static_cast<std::size_t>(maxStates)) &&
                (cutoffEV == 0. || energyHartree * Hartree <= cutoffEV);
        }
    };

    struct SpectrumRange {
        double lower = 0.;
        double upper = 0.;

        // Zero means automatic at either end. Wavelength reverses the endpoints.
        SpectrumRange fromEV(SpectrumUnit unit) const;
        SpectrumRange toEV(SpectrumUnit unit) const;
    };

    struct AbsorptionPlot {
        SpectrumUnit unit = SpectrumUnit::ElectronVolt;
        SpectrumRange range;
        // Increasing abscissa, with discrete weights or densities per axis unit.
        std::vector<std::pair<double, double>> points;
    };

    struct SpectrumReference {
        enum class Type {
            None,
            RHF,
            UHF
        };

        struct Nucleus {
            unsigned int Z;
            Vector3D<double> positionBohr;
        };

        Type type = Type::None;

        double energyHartree = 0.;

        std::vector<Nucleus> geometry;

        std::vector<bool> occupiedAlpha;
        std::vector<bool> occupiedBeta;
    };

    class ElectronicSpectrum {
    public:
        enum class LineShape {
            Stick,
            Gaussian,
            Lorentzian
        };

        double getPopulation(unsigned int state) const
        {
            return state < populations.size() ? populations[state] : 0.;
        }

        double getAbsorptionWeight(const ElectronicTransition& transition) const
        {
            return getPopulation(transition.lowerState) * transition.getOscillatorStrength();
        }

        double getPhotonRate(const ElectronicTransition& transition) const
        {
            return getPopulation(transition.upperState) * transition.getEinsteinA();
        }

        double getEmittedPowerHartreePerSecond(const ElectronicTransition& tr) const
        {
            return tr.energy * getPhotonRate(tr);
        }

        double getLineProfile(double offsetHartree) const
        {
            if (lineShape == LineShape::Stick)
                throw std::logic_error("Sticks have discrete weights");

            if (!std::isfinite(fwhmHartree) || fwhmHartree <= 0.)
                throw std::invalid_argument("FWHM must be finite and positive");

            const double x = 2. * offsetHartree / fwhmHartree;

            if (lineShape == LineShape::Gaussian)
                return 2. * std::sqrt(std::log(2.) / M_PI) * std::exp2(-x * x) / fwhmHartree;

            return 2. / (M_PI * fwhmHartree * (1. + x * x));
        }

        double getAbsorptionDensity(double energyHartree) const
        {
            double sum = 0.;

            for (const auto& transition : transitions)
                sum += getAbsorptionWeight(transition) * getLineProfile(energyHartree - transition.energy);

            return sum;
        }

        // Broaden in energy before changing the spectral coordinate.
        AbsorptionPlot absorptionPlot(SpectrumUnit unit, SpectrumRange windowEV = {},
            const std::atomic_bool* cancel = nullptr) const;

        // (photon energy in eV, oscillator strength per eV). Zero selects automatic bounds.
        std::vector<std::pair<double, double>> sampleAbsorptionEV(
            double maxEV = 0., const std::atomic_bool* cancel = nullptr) const;

        double getPhotonRateDensity(double energyHartree) const
        {
            double sum = 0.;

            for (const auto& transition : transitions)
                sum += getPhotonRate(transition) * getLineProfile(energyHartree - transition.energy);

            return sum;
        }

        double getEmittedPowerDensity(double energyHartree) const
        {
            double sum = 0.;

            for (const auto& transition : transitions)
                sum += getEmittedPowerHartreePerSecond(transition) * getLineProfile(energyHartree - transition.energy);

            return sum;
        }

        static SpectrumReference captureReference(const HartreeFock::HartreeFockAlgorithm& hf);

        std::vector<ElectronicTransition> transitions;

        std::vector<double> populations{ 1.0 };

        LineShape lineShape = LineShape::Stick;

        double fwhmHartree = 0.;

        SpectrumReference reference;
        // Actual CIS or TDHF solver. For guided or EOM runs this describes
        // the CIS seeds only. Automatic means no such solve was needed.
        CISAlgorithm cisAlgorithm = CISAlgorithm::Automatic;
    };

    // Integrated weights can be IR intensities, photon rates, or other observables.
    // Grouping and visibility only affect display. Inputs need not be energy ordered.
    struct WeightedLine {
        double energyHartree, weight;
    };

    AbsorptionPlot SampleLines(std::vector<WeightedLine> lines, SpectrumUnit unit,
        ElectronicSpectrum::LineShape shape = ElectronicSpectrum::LineShape::Stick,
        double fwhmHartree = 0., SpectrumRange windowEV = {},
        const std::atomic_bool* cancel = nullptr, double groupingHartree = 0.,
        double visibility = 0.);

    struct BandMaxima {
        double absorptionCm = 0., emissionCm = 0., gridErrorCm = 0.;
        std::optional<double> shiftCm;
        std::string diagnostic; // reason for withholding the shift
    };

    // Both profiles use a common wavenumber grid, irrespective of the plot axis.
    // Search the full bands before checking whether the display window clips a peak.
    BandMaxima CompareBands(const std::vector<WeightedLine>& absorption,
        const std::vector<WeightedLine>& emission, ElectronicSpectrum::LineShape profile,
        double widthCm, SpectrumRange windowEV = {}, const std::atomic_bool* cancel = nullptr);

}
