#pragma once
#include "InfraredMeasurement.h"
#include "LinearRovibrational.h"

namespace HartreeFock {
    // Also used by gas-cell input validation before any electronic work.
    void ValidateCO2CollisionTemperature(double temperatureK);

    // All rate coefficients below are HWHM equivalents in cm^-1 per atm.
    // The energy zero of each rotor ladder is immaterial.
    struct CO2Transfer {
        double up=0., down=0.;
        double loss() const { return up+down; }
    };
    struct CO2CollisionRates {
        double capture=0.;
        std::vector<std::vector<CO2Transfer>> rates; // [|l|][J]
        double width(int j,int u,int l=0,int v=0) const;
        double coupling(int j,int u,int l=0,int v=0) const; // to j+2,u+2, positive magnitude
    };
    CO2CollisionRates CO2SelfCollisions(double temperatureK,double rotorBcm,int maxJ,int maxL,
        const std::atomic_bool* cancel=nullptr,int quadratureOrder=32);

    // 14N2 perturber. B in inverse cm, axial quadrupole magnitude and
    // CO2-N2 dispersion in atomic units. Rates are per atm of nitrogen.
    struct NitrogenPartner {
        double rotorBcm, quadrupoleMagnitude, crossC6;
    };
    NitrogenPartner CalculatedNitrogenPartner();
    CO2CollisionRates CO2NitrogenCollisions(double temperatureK,double rotorBcm,int maxJ,int maxL,
        NitrogenPartner partner,const std::atomic_bool* cancel=nullptr,int quadratureOrder=32);

    // Reorder only the private gas-cell line list by isotope, vibrational
    // pair, parity, branch and J ladder. One call per isotopologue.
    void AppendCO2Lines(std::vector<InfraredLine>& output,
        const std::vector<LinearRovibrationalLine>& lines,double massU,double fraction,
        double cutoffKmPerMol,const CO2CollisionRates* rates,bool mix,const std::atomic_bool* cancel,
        const CO2CollisionRates* foreign=nullptr,double foreignMoleFraction=0.);
}
