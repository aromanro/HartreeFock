#pragma once

#include "ElectronicSpectrum.h"
#include "SpinOrbitalCCSD.h"
#include <vector>

namespace HartreeFock {

    class EOMCCSD {
    public:
        explicit EOMCCSD(RestrictedHartreeFock& hf);
        explicit EOMCCSD(UnrestrictedHartreeFock& hf);

        // RHF singlets or the full UHF spin-conserving sector. Optional
        // (T)(a)* shifts apply after selection of the relaxed parent roots.
        Spectral::ElectronicSpectrum spectrum(Spectral::ExcitationLimits limits = {}, bool triples = false);

        // For a scan, select the relaxed parent root before any star shift.
        double excitationEnergy(int root, bool triples = false);

    private:
        Spectral::ElectronicSpectrum evaluate(Spectral::ExcitationLimits limits, bool triples, bool lastEnergyOnly);
        Spectral::SpectrumReference reference;
        SpinOrbitalCCSD cc;
        std::vector<Eigen::MatrixXd> generators; // verified rotations in spin-orbital order
    };

}
