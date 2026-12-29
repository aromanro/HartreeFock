#pragma once

#include "Relativity.h"
#include "SpinOrbital.h"

namespace HartreeFock::RelativityDetail {
    Spectral::SpectrumReference validateReference(const HartreeFockAlgorithm&, std::size_t limit);
    void validateParent(const HartreeFockAlgorithm&, const CIResult&, std::size_t limit);
    int twiceSpin(double ss, const ActiveSpace&);

    // CIS uses singly excited determinants only, even when the FCI dimension
    // in the same orbital basis would exceed the determinant index type.
    ActiveSpace cisSpace(int orbitals,int occupied);

    // SpinOrbital uses interleaved beta,alpha. The Slater determinants in
    // CI and in the sparse CIS adapter use two contiguous alpha,beta blocks.
    constexpr int spinSlot(SpinOrbital orbital, int k)
    {
        return orbital.mo + (orbital.spin == Spin::Beta ? k : 0);
    }
}
