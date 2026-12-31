#pragma once
#include "ComputationThread.h"

#include "Options.h"

#include "Molecule.h"
#include "ElectronicSpectrum.h"
#include "DeltaSCF.h"
#include "NOCI.h"

#include <atomic>
#include <memory>
#include <mutex>
#include <vector>

#include <optional>

namespace HartreeFock {
	class HartreeFockAlgorithm;
};

class CHartreeFockDoc;

struct SpectrumRun
{
	SpectrumTarget target = SpectrumTarget::Molecule;
	SpectrumMethod method = SpectrumMethod::CIS;
	Spectral::ExcitationLimits limits;
	HartreeFock::CISettings ci;
	HartreeFock::CISummary ciSummary;
	HartreeFock::DeltaSCFOptions delta;
	HartreeFock::NOCIOptions noci;
	double nociSpin = 0., nociGroundShiftHartree = 0.;
	int nociDiscarded = 0;
	double cisPairWeight = 0., cisEnergyHartree = 0.;
	double spinSquared = 0., determinantOverlap = 0.;
	std::optional<double> singletEnergyHartree;
	std::optional<HartreeFock::SpinProjectionInfo> spinProjection;
	bool diffuseH = false;
	bool reducedMassH = false;
	double bondAngstrom = 0.;
	double minEV = 0.;
	double maxEV = 0.;
	Spectral::ElectronicSpectrum spectrum;
	Spectral::AbsorptionPlot plot;

	bool IsDarkDelta() const
	{
		return method == SpectrumMethod::DeltaSCF && DarkStateCount() != 0;
	}

	bool IsDarkLine(const Spectral::ElectronicTransition& line) const
	{
		// Match the stick visibility threshold for the selected transitions.
		return spectrum.getAbsorptionWeight(line) <= 1e-12;
	}

	size_t DarkStateCount() const
	{
		size_t count = 0;
		for (const auto& line : spectrum.transitions)
			if (IsDarkLine(line)) ++count;
		return count;
	}

	bool HasReference() const
	{
		return spectrum.reference.type != Spectral::SpectrumReference::Type::None;
	}
};

class HartreeFockThread :
	public ComputationThread
{
protected:
	std::atomic_bool terminate;
	CHartreeFockDoc* m_Doc;

	Systems::Molecule molecule;
	std::mutex algorithmMutex;
	std::unique_ptr<HartreeFock::HartreeFockAlgorithm> algorithm;

	int m_firstIndex;
	int m_endIndex;

	double angle;

	bool converged;

	Systems::AtomWithShells atom1, atom2;
	Options opt;

public:
	HartreeFockThread(const Options& options, CHartreeFockDoc* doc, int firstIndex = 0, int endIndex = 0);
	~HartreeFockThread() override;

	// Only these counters are read by the UI before joining the worker.
	std::atomic_int pointsProcessed{0};
	std::atomic<const wchar_t*> spectrumStage{L"Hartree-Fock reference"};
	std::vector<std::tuple<double, double, double>> results;
	std::vector<HartreeFock::CISequencePoint> trackedResults;
	std::optional<SpectrumRun> spectrumRun;

	void Calculate() noexcept override;
	void Terminate();
	// Shared setup for an absorption spectrum or a driven dipole response.
	// The returned reference belongs to this worker. Null on cancellation.
	HartreeFock::HartreeFockAlgorithm* PrepareSpectrumReference(const SpectrumRun& run);
	bool Converged() const;
	const char* FailureMessage() const { return failure; } // Read after join().
	const char* SkippedMessage() const { return skipped; } // The first point left out. Read after join().

	bool computeFirstAtom;
	bool computeSecondAtom;

	double firstAtomEnergy;
	double secondAtomEnergy;

private:
	char failure[512] = {};
	char skipped[512] = {};
	double position = 0;
	unsigned int atomicNumber = 0;

	bool SetAlgorithm(bool restricted);
	void PrepareMolecule();
	void SetBondLength(double length);
	void ApproachStart(const BondLengthScan& scan);
	void Scan();
	double CalculatePoint(HartreeFock::CISequence* sequence = nullptr,
		HartreeFock::CISequencePoint* corrected = nullptr);
	double ComputeAtom(const Systems::AtomWithShells& atom);
	void CalculateSpectrum();
};

