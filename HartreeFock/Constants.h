#pragma once

// CODATA 2022, https://physics.nist.gov/cuu/Constants/Table/allascii.txt
constexpr double Hartree = 27.211386245981; // eV per hartree
constexpr double Bohr = 0.529177210544;     // angstroms per bohr
constexpr double ElectronMassesPerU = 1822.88848628;
constexpr double BoltzmannHartreePerK = 8.617333262145e-5 / Hartree;

// One atomic unit of dipole is e * a0. One debye is 1e-21 / c in C m
// with c in m/s (https://cccbdb.nist.gov/dipunitsx.asp).
constexpr double DebyePerAtomicUnit = 1.602176634e-19 * (Bohr * 1e-10) * 299792458. * 1e21;

const double energyConvergenceDIIS = 1E-11;
const double energyConvergence = 1E-13;

const double rmsDConvergence = 1E-10;
const double diisConvergence = 1E-10;

const double CCenergyConvergenceDIIS = 1E-12;
const double CCdiisConvergence = 1E-10;


