#pragma once

#include "Relativity.h"
#include "SpinOrbital.h"
#include <functional>

namespace HartreeFock { struct SurfacePoint; }

namespace HartreeFock::RelativityDetail {
    Spectral::SpectrumReference validateReference(const HartreeFockAlgorithm&, std::size_t limit);
    void validateParent(const HartreeFockAlgorithm&, const CIResult&, std::size_t limit);
    int twiceSpin(double ss, const ActiveSpace&);
    void selectCharges(const Systems::Molecule&, const SpinOrbitOptions&, SpinOrbitIntegrals&);

    // At a retained spin-free triplet geometry, solve the lowest singlet
    // and inspect both states while the matching HF integrals are live.
    using ParentVisitor = std::function<void(HartreeFockAlgorithm&, const CIResult& triplet,
        const CIResult& singlet)>;
    SurfacePoint singletAtTriplet(const SurfacePoint&, const ParentVisitor&, const std::atomic_bool*);

    // Optional fixed-frame CI handoff for relaxed phosphorescence. The
    // ordinary fixed-geometry adapter just uses the selected HF orbitals.
    struct TripletMatch {
        const CIResult& triplet;
        const CIResult& singlet;
        int parent = -1;
        double tripletOverlap = 0., singletOverlap = 0.;
    };
    void preflightSpinOrbitCI(int orbitals, const CISize&, int count, const SpinOrbitOptions&);
    SpinOrbitResult spinOrbitCI(HartreeFockAlgorithm&, PostHFMethod, const CISettings&,
        int count, const SpinOrbitOptions&, TripletMatch*);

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
