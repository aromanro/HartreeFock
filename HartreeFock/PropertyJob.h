#pragma once
#include "Relaxation.h"
#include "Relativity.h"
#include "Phosphorescence.h"
#include "Anharmonic.h"
#include "CollisionParameters.h"
#include <array>
#include <optional>

namespace HartreeFock {
    enum class PropertyTask { Energy, Derivatives, Optimize, Infrared, SpinOrbit, Relaxation,
                              RadialIR, RadialEmission, Phosphorescence, VibronicPhosphorescence, AnharmonicIR };
    // Default keeps absorption for fixed-geometry SOC and photons for emission jobs.
    enum class Observation { Absorption, Photons, Power, Default };
    enum class RadialModel { DVR, Compare, Fitted };
    // Grids, corrections and molecular response are copied into PropertyJob.
    // Only the thermodynamic and line-shape settings are display-only.
    enum class InfraredSignal { AbsorbedFraction, Transmission, Absorbance };
    struct CollisionMomentSelection {
        // Auto uses MP2 plus the optical grid's CC correction if present.
        std::optional<CollisionMomentMethod> method;
        int correctionBasis=-1; // catalog index for explicit Composite

        bool operator==(const CollisionMomentSelection& other) const {
            return method==other.method &&
                (method!=CollisionMomentMethod::Composite || correctionBasis==other.correctionBasis);
        }
    };
    struct InfraredOptions {
        bool enabled = false, naturalCO2 = false, sincSquared = false;
        bool co2SelfWidth = false, waterSelfWidth = false;
        bool waterStateWidths = false, waterLineMixing = false;
        bool co2StateWidths = false, co2LineMixing = false, co2InNitrogen = false;
        bool molecularWidths = false, molecularStateWidths = false, molecularLineMixing = false;
        CollisionMomentSelection moments;
        std::string partnerXYZ; // optional neutral balance gas, angstrom
        double partnerEvenWeight=1., partnerOddWeight=1.; // J parity or C2 exchange
        InfraredSignal signal = InfraredSignal::AbsorbedFraction;
        double temperatureK = 296.75, pressureBar = 1.02, moleFraction = 1.;
        double lengthMm = 30.28, hwhmCmPerAtm = .056154633623578414;
        double resolutionCm = 1., sampleStepCm = .1;
        bool co2Grid = false;
        bool waterGrid = false;
        bool waterCoupling = false; // resolve low H2O bands with a coupled rotor on replot
        int correctionBasis = -1; // GUI basis catalog entry, negative for MP2 alone
        std::string fieldPath, correctionPath; // UTF-8, empty for an electronic calculation
    };
    double CO2SelfWidth(double temperatureK);
    double WaterSelfWidth(double temperatureK);
    InfraredOptions CO2CellPreset();
    InfraredOptions WaterCellPreset();
    void ValidateInfraredOptions(const InfraredOptions&);
    struct SymmetricGridOptions {
        std::optional<Chemistry::Basis> correction;
        std::string correctionName;
        std::string fieldPath, correctionPath;
    };
    using CO2GridOptions = SymmetricGridOptions; // existing numerical clients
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
        int upperLevels = 0; // zero keeps the original equal radial level counts
        ForceFieldOptions forceField;
        std::optional<SymmetricGridOptions> co2Grid, waterGrid;
        bool molecularCollisions = false;
        CollisionMomentSelection moments;
        std::optional<Chemistry::Basis> momentCorrection; // owned across asynchronous calculations
        std::string molecularBasisName, momentCorrectionName;
        std::string partnerXYZ;
        std::optional<Chemistry::Basis> partnerBasis;
        int jobs = 0; // 0 selects a worker count from CPU and memory availability
        std::optional<Chemistry::Basis> preconditionerBasis; // owned across asynchronous calculations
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
        std::optional<PhosphorescenceResult> phosphorescence;
        std::optional<AnharmonicField> forceField;
        std::optional<NormalModes> co2Modes;
        std::optional<NormalModes> waterModes;
        std::optional<CollisionParameters> molecularParameters, partnerParameters;
        std::optional<Systems::Molecule> partnerGeometry;
        double waterEnergy=0., waterDipole=0.;
        double mp2RadiusBohr = 0.;
        std::string archiveDescription;
    };
    struct CoupledRotorSettings {
        bool enabled=false, coriolis=true;
        int states=0; // 0 selects 40 for tops or all retained levels for linear molecules
        std::optional<int> maxLowerJ;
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
        bool hermanWallis = true; // general harmonic and VCI rotors, replot only
        Observation observable = Observation::Default;
        Eigen::VectorXd massesU;
        std::vector<double> populations; // optional explicit mixed-state populations
        std::optional<int> maxQuanta, levels, upperLevels; // replot without changing the saved job
        std::optional<int> populatedLevels, maxJ; // radial IR lower-state limits
        // Linear even/odd J or symmetric/antisymmetric under the detected C2 exchange.
        double evenSpinWeight = 1., oddSpinWeight = 1.;
        bool absoluteIR = false; // harmonic and anharmonic integrated intensities in km/mol
        RotorModel rotor;
        CoupledRotorSettings coupled; // all-mode VCI, replot only
        RadialModel radialModel = RadialModel::DVR;
        AnharmonicOptions anharmonic;
        InfraredOptions infrared;
        Spectral::CISAlgorithm radialAlgorithm = Spectral::CISAlgorithm::Automatic;
        int jobs = 0; // independent of electronic settings for a display-only replot
    };
    struct MolecularBands {
        // Vibrational overlap sums before energy filtering, independent of display thresholds.
        double absorptionProbability, emissionProbability;
        double totalOscillatorStrength, totalEmission;
        std::optional<Spectral::BandMaxima> maxima;
        std::optional<double> cutoffChangeCm; // largest peak movement when removing the last shell
    };
    struct PropertyOutput {
        Spectral::AbsorptionPlot plot;
        std::vector<Spectral::WeightedLine> lines;
        std::string report;
        std::string ordinate;
        std::optional<MolecularBands> bands;
        std::optional<RadialDiagnostics> radialIR;
        bool radialCutoffWarning = false;
        std::optional<RadialFit> radialFit;
        std::optional<AnharmonicSpectrum> anharmonic;
        bool generalRotor = false;
        // Actual solvers after any retries, lower surface first.
        std::optional<std::array<Spectral::CISAlgorithm,2>> radialEmissionAlgorithms;
    };

    PropertyResult CalculateProperties(const PropertyJob&, const std::atomic_bool* cancel=nullptr,
        const std::function<void(const OptimizationStep&)>& optimizationProgress={},
        const PropertyProgress& progress={});
    PropertyOutput PresentProperties(const PropertyResult&, const PropertyDisplay&,
        const std::atomic_bool* cancel=nullptr, const PropertyProgress& progress={});
    // Eligibility for automatic VCI rotation. The complete force field and
    // ordering of the four vibrational modes are checked separately.
    bool SupportsCO2Rotation(const Systems::Molecule&,const Eigen::VectorXd& massesU={});
    // Both the natural mixture and the symmetric grid start with 16O-12C-16O.
    bool SupportsNaturalCO2(const Systems::Molecule&,const Eigen::VectorXd& massesU={});
    std::string GeometryXYZ(const Systems::Molecule&,GeometryUnit);
}
