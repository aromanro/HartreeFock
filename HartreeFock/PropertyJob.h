#pragma once
#include "Relaxation.h"
#include "Relativity.h"

namespace HartreeFock {
    enum class PropertyTask { Energy, Derivatives, Optimize, Infrared, SpinOrbit, Relaxation,
                              RadialIR, RadialEmission };
    enum class Observation { Absorption, Photons, Power };
    struct PropertyJob {
        PropertyTask task = PropertyTask::Derivatives;
        SurfaceSpec surface;
        DerivativeRequest derivatives;
        SpinOrbitOptions soc;
        int parents = 0;
        bool mixModes = false, enforceAtomicSymmetry = false;
        int maxQuanta = 6;
        Eigen::VectorXd massesU, radiiBohr;
        int levels = 3, populatedLevels = 1, maxJ = 10;
    };

    // Expensive, geometry-dependent data. Keep separate from display and
    // population choices so that a replot never initiates a new SCF solve.
    struct PropertyResult {
        PropertyJob job;
        Systems::Molecule geometry;
        std::optional<OptimizationResult> optimization;
        std::optional<DerivativeResult> derivatives;
        std::optional<SpinOrbitResult> soc;
        std::optional<RelaxationResult> relaxation;
        std::optional<DiatomicCurve> curve;
    };
    struct PropertyDisplay {
        Spectral::SpectrumUnit unit = Spectral::SpectrumUnit::InverseCentimeter;
        Spectral::ElectronicSpectrum::LineShape profile = Spectral::ElectronicSpectrum::LineShape::Stick;
        Spectral::SpectrumRange rangeEV;
        double widthCm = 5., temperatureK = 0.;
        std::optional<double> groupingCm; // absent uses the SOC degeneracy tolerance or exact coincidences
        double stickThreshold = 0.;
        // Avoid autoscaling a wholly dark IR spectrum to its roundoff noise.
        // This affects the plot only. Zero displays all positive weights.
        double irNoiseFloor = 1.e-18;
        bool resolveRotation = false;
        Observation observable = Observation::Absorption;
        Eigen::VectorXd massesU;
        std::vector<double> populations; // optional explicit mixed-state populations
    };
    struct PropertyOutput {
        Spectral::AbsorptionPlot plot;
        std::vector<Spectral::WeightedLine> lines;
        std::string report;
        std::string ordinate;
    };

    PropertyResult CalculateProperties(const PropertyJob&, const std::atomic_bool* cancel=nullptr,
        const std::function<void(const OptimizationStep&)>& progress={});
    PropertyOutput PresentProperties(const PropertyResult&, const PropertyDisplay&,
        const std::atomic_bool* cancel=nullptr);
    std::string GeometryXYZ(const Systems::Molecule&,GeometryUnit);
}
