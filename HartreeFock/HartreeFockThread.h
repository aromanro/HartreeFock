#pragma once
#include "ComputationThread.h"

#include "Options.h"

#include "Molecule.h"
#include "ElectronicSpectrum.h"
#include "DeltaSCF.h"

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
	enum class Target { Molecule, Atom1, Atom2 };
	Target target = Target::Molecule;
	SpectrumMethod method = SpectrumMethod::CIS;
	Spectral::ExcitationLimits limits;
	HartreeFock::DeltaSCFOptions delta;
	double cisPairWeight = 0., cisEnergyHartree = 0.;
	double spinSquared = 0., determinantOverlap = 0.;
	std::optional<double> singletEnergyHartree;
	std::optional<HartreeFock::SpinProjectionInfo> spinProjection;
	bool diffuseH = false;
	double bondAngstrom = 0.;
	double minEV = 0.;
	double maxEV = 0.;
	Spectral::ElectronicSpectrum spectrum;
	Spectral::AbsorptionPlot plot;

	bool IsDarkDelta() const
	{
		// Match the stick visibility threshold for the selected transition.
		return method == SpectrumMethod::DeltaSCF && !spectrum.transitions.empty() &&
			spectrum.getAbsorptionWeight(spectrum.transitions.front()) <= 1e-12;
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

	std::vector<std::tuple<double, double, double>> results;
	std::optional<SpectrumRun> spectrumRun;

	void Calculate() noexcept override;
	void Terminate();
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
	double CalculatePoint();
	double ComputeAtom(const Systems::AtomWithShells& atom);
	void CalculateSpectrum();
};

