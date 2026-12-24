#pragma once
#include "ComputationThread.h"

#include "Options.h"


#include "Molecule.h"

#include <atomic>
#include <memory>
#include <mutex>
#include <vector>

namespace HartreeFock {
	class HartreeFockAlgorithm;
};

class CHartreeFockDoc;

class HartreeFockThread :
	public ComputationThread
{
protected:
	std::atomic_bool terminate;
	CHartreeFockDoc* m_Doc;

	Systems::Molecule molecule;
	std::mutex algorithmMutex;
	std::unique_ptr<HartreeFock::HartreeFockAlgorithm> algorithm;

	double m_start;
	double m_end;
	double m_step;

	double angle;

	bool converged;

	Systems::AtomWithShells atom1, atom2;
	Options opt;

public:
	HartreeFockThread(const Options& options, CHartreeFockDoc* doc, const double start, const double end, const double step);
	~HartreeFockThread() override;

	std::vector<std::tuple<double, double, double>> results;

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
	void SetBondLength(double length);
	void ApproachStart();
	void Scan();
	double ComputeAtom(const Systems::AtomWithShells& atom);
};

