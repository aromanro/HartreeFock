#pragma once

#include "ElectronicSpectrum.h"
#include "SpinOrbitalCCSD.h"

namespace HartreeFock {

    class EOMCCSD {
    public:
        explicit EOMCCSD(RestrictedHartreeFock& hf);
        explicit EOMCCSD(UnrestrictedHartreeFock& hf);

        // RHF singlets or the full UHF spin-conserving sector. Optional
        // (T)(a)* shifts apply after selection of the relaxed parent roots.
        Spectral::ElectronicSpectrum spectrum(Spectral::ExcitationLimits limits = {}, bool triples = false);

    private:
        Spectral::SpectrumReference reference;
        SpinOrbitalCCSD cc;
    };

}
