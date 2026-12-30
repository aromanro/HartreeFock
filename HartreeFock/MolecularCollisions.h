#pragma once
#include "CollisionParameters.h"
#include "Vibrations.h"
#include "InfraredMeasurement.h"
#include <array>

namespace HartreeFock {
    // The response moments must use the same COM and Cartesian frame as
    // the rotor. Bath populations use the supplied spin weights when known.
    struct CollisionSpecies {
        const NormalModes& rotor;
        const CollisionParameters& response;
        double evenSpinWeight=1., oddSpinWeight=1.;
    };
    struct PairCapture {
        double dispersion=0., induction=0., orientation=0.; // C6 in atomic units
        double width=0.; // cm^-1/atm of this perturber
    };
    struct MolecularJump {
        int target,rank;
        std::complex<double> phase;
        // Partial-pressure-weighted directional rates, indexed by
        // perturber (self, foreign), then its multipole (dipole, quadrupole).
        std::array<double,4> rates{};
    };
    struct MolecularLevel {
        int J=0;
        double energyCm=0.,loss=0.;
        std::vector<MolecularJump> jumps;
        const MolecularJump* jump(int target,int rank) const;
    };
    struct MolecularCollisionRates {
        bool linear=false;
        int stride=0; // linear: number of J values per |l| ladder
        PairCapture self,foreign;
        double capture=0.; // common effective HWHM per atmosphere of mixture
        std::vector<MolecularLevel> levels;
        int index(int j,int sublevel) const;
        double width(int lower,int upper) const;
    };
    // maxJ=-1 requests only common capture. Include |l|=1 for linear
    // perpendicular fundamentals, higher ladders for resolved hot bands.
    MolecularCollisionRates MolecularCollisions(const CollisionSpecies& absorber,
        const CollisionSpecies* partner,double moleFraction,double temperatureK,
        int maxJ=-1,int maxLinearL=0,const std::atomic_bool* cancel=nullptr,
        int jobs=0,const PropertyProgress& progress={},int order=8);

    // Input in km/mol. Preserve integrated strengths and line centers.
    std::vector<InfraredLine> MolecularGasLines(const std::vector<RotationalLine>& lines,
        double massU,const MolecularCollisionRates&,bool mix,const std::atomic_bool* cancel=nullptr);

    // Keep the grid workflows' vibration-dependent optical lines and map
    // their phases/quantum numbers to the equilibrium collision rotor.
    struct LinearRovibrationalLine;
    void AppendLinearMolecularGasLines(std::vector<InfraredLine>& output,
        const std::vector<LinearRovibrationalLine>& lines, double massU,double fraction,
        double cutoff,const MolecularCollisionRates& rates,bool mixing,const std::atomic_bool* cancel=nullptr);
    void WaterMolecularPhases(std::vector<RotationalLine>& lines,const NormalModes& modes,
        int maxJ,const std::atomic_bool* cancel=nullptr);
}
