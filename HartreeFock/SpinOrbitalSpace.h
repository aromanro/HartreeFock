#pragma once

#include "SpinOrbital.h"
#include "RestrictedHartreeFock.h"
#include "ElectronicSpectrum.h"
#include "UnrestrictedHartreeFock.h"

#include <vector>
#include <stdexcept>
#include <climits>

namespace HartreeFock {

    class SpinOrbitalSpace
    {
    public:
        struct Location
        {
            bool occupied;
            int index;
        };

        SpinOrbitalSpace(const std::vector<bool>& occupiedAlpha, const std::vector<bool>& occupiedBeta)
        {
            if (occupiedAlpha.empty() || occupiedAlpha.size() != occupiedBeta.size() || occupiedAlpha.size() > INT_MAX / 2)
                throw std::invalid_argument("Invalid spin orbital occupation masks");

            const int n = static_cast<int>(occupiedAlpha.size());

            m_locations.resize(2 * n);

            for (int p = 0; p < n; ++p)
            {
                addOrbital({ Spin::Beta, p }, occupiedBeta[p]);
                addOrbital({ Spin::Alpha, p }, occupiedAlpha[p]);
            }
        }

        explicit SpinOrbitalSpace(const RestrictedHartreeFock& hf)
            : SpinOrbitalSpace(Spectral::ElectronicSpectrum::captureReference(hf), hf.eigenvals, hf.eigenvals)
        {}

        explicit SpinOrbitalSpace(const UnrestrictedHartreeFock& hf)
            : SpinOrbitalSpace(Spectral::ElectronicSpectrum::captureReference(hf), hf.eigenvalsplus, hf.eigenvalsminus)
        {}

        int numberOfOccupied() const noexcept
        {
            return static_cast<int>(m_occupied.size());
        }

        int numberOfVirtual() const noexcept
        {
            return static_cast<int>(m_virtual.size());
        }

        const SpinOrbital& occupied(int i) const
        {
            return m_occupied.at(i);
        }

        const SpinOrbital& virtualOrbital(int a) const
        {
            return m_virtual.at(a);
        }

        Location locate(const SpinOrbital& orbital) const
        {
            if (orbital.mo < 0 ||
                orbital.mo >= static_cast<int>(m_locations.size() / 2))
            {
                throw std::out_of_range("Invalid molecular orbital index");
            }

            return m_locations.at(orbital.interleavedIndex());
        }

        bool hasEnergies() const noexcept
        {
            return !m_energies.empty();
        }

        double occupiedEnergy(int i) const
        {
            return energy(occupied(i));
        }

        double virtualEnergy(int a) const
        {
            return energy(virtualOrbital(a));
        }

    private:
        SpinOrbitalSpace(
            const Spectral::SpectrumReference& ref,
            const Eigen::VectorXd& energiesAlpha,
            const Eigen::VectorXd& energiesBeta)
            : SpinOrbitalSpace(ref.occupiedAlpha, ref.occupiedBeta)
        {
            const int n = static_cast<int>(ref.occupiedAlpha.size());

            if (energiesAlpha.size() != n || energiesBeta.size() != n || !energiesAlpha.allFinite() || !energiesBeta.allFinite())
                throw std::invalid_argument("Invalid molecular orbital energies");

            m_energies.resize(2 * n);

            for (int p = 0; p < n; ++p)
            {
                const SpinOrbital alpha{ Spin::Alpha, p };
                const SpinOrbital beta{ Spin::Beta, p };

                m_energies[alpha.interleavedIndex()] = energiesAlpha(p);
                m_energies[beta.interleavedIndex()] = energiesBeta(p);
            }
        }

        void addOrbital(const SpinOrbital& orbital, bool occupied)
        {
            auto& list = occupied ? m_occupied : m_virtual;

            const int index = static_cast<int>(list.size());

            list.push_back(orbital);

            m_locations[orbital.interleavedIndex()] =
            { occupied, index };
        }

        double energy(const SpinOrbital& orbital) const
        {
            if (!hasEnergies())
                throw std::logic_error("Orbital energies are unavailable");

            return m_energies.at(orbital.interleavedIndex());
        }

        std::vector<SpinOrbital> m_occupied;
        std::vector<SpinOrbital> m_virtual;

        std::vector<Location> m_locations;
        std::vector<double> m_energies;
    };

}
