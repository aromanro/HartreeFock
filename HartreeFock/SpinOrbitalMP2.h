#pragma once

#include "SpinOrbitalSpace.h"
#include "MOIntegrals.h"

#include <unsupported/Eigen/CXX11/Tensor>
#include <stdexcept>

namespace HartreeFock {

    class SpinOrbitalMP2
    {
    public:
        explicit SpinOrbitalMP2(RestrictedHartreeFock& hf,
            const GaussianIntegrals::MolecularOrbitalsIntegralsRepository* spatial = nullptr)
            : m_space(hf), m_eri(hf, spatial)
        {
            initializeRestricted(hf);
        }

        explicit SpinOrbitalMP2(const RestrictedHartreeFock& hf,
            const GaussianIntegrals::MolecularOrbitalsIntegralsRepository* spatial = nullptr)
            : m_space(hf), m_eri(hf, spatial)
        {
            initializeRestricted(hf);
        }

    private:
        template<class HF>
        void initializeRestricted(HF& hf)
        {
            initialize();

            hf.VisitMp2Amplitudes(
                [&](int i, int j, int a, int b, double d)
                {
                    for (Spin s : { Spin::Alpha, Spin::Beta })
                    {
                        for (Spin t : { Spin::Alpha, Spin::Beta })
                        {
                            const int I = index(s, i, true);
                            const int J = index(t, j, true);

                            const int A = index(s, a, false);
                            const int B = index(t, b, false);

                            if (I == J || A == B)
                                continue;

                            m_t(I, J, A, B) += d;
                            m_t(I, J, B, A) -= d;
                        }
                    }
                },
                1e-8,
                [&](int p, int q, int r, int s)
                {
                    return m_eri.get(Spin::Alpha, p, q, Spin::Alpha, r, s);
                });

            if (hf.terminate)
                throw std::runtime_error("RHF MP2 construction cancelled");
        }

    public:
        explicit SpinOrbitalMP2(UnrestrictedHartreeFock& hf)
            : m_space(hf), m_eri(hf)
        {
            initializeUnrestricted(hf);
        }

        SpinOrbitalMP2(const UnrestrictedHartreeFock& hf, const MOIntegrals& eri)
            : m_space(hf), m_eri(eri)
        {
            if (!eri.belongsTo(hf))
                throw std::invalid_argument("MP2 integrals belong to a different UHF reference");

            initializeUnrestricted(hf);
        }

        const SpinOrbitalSpace& space() const
        {
            return m_space;
        }

        MOIntegrals& integrals()
        {
            return m_eri;
        }

        const Eigen::Tensor<double, 4>& amplitudes() const
        {
            return m_t;
        }

    private:
        template<class HF>
        void initializeUnrestricted(HF& hf)
        {
            initialize();

            hf.VisitMp2Amplitudes(
                [&](bool up, bool tau,
                    int i, int j, int a, int b, double d)
                {
                    const Spin s = spin(up);
                    const Spin t = spin(tau);

                    const int I = index(s, i, true);
                    const int J = index(t, j, true);

                    const int A = index(s, a, false);
                    const int B = index(t, b, false);

                    m_t(I, J, A, B) = d;
                    m_t(J, I, A, B) = -d;
                    m_t(I, J, B, A) = -d;
                    m_t(J, I, B, A) = d;
                },
                1e-8,
                [&](bool up, int p, int q,
                    bool tau, int r, int s)
                {
                    return m_eri.get(spin(up), p, q, spin(tau), r, s);
                });

            if (hf.terminate)
                throw std::runtime_error("UHF MP2 construction cancelled");
        }

        static Spin spin(bool up)
        {
            return up ? Spin::Alpha : Spin::Beta;
        }

        void initialize()
        {
            const int no = m_space.numberOfOccupied();
            const int nv = m_space.numberOfVirtual();

            m_t.resize(no, no, nv, nv);

            if (m_t.size() != 0)
                m_t.setZero();
        }

        int index(Spin s, int mo, bool occupied) const
        {
            const auto loc = m_space.locate({ s, mo });

            if (loc.occupied != occupied)
                throw std::logic_error("Incorrect MP2 orbital type");

            return loc.index;
        }

        SpinOrbitalSpace m_space;
        MOIntegrals m_eri;

        Eigen::Tensor<double, 4> m_t;
    };

}
