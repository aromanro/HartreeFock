#pragma once

#include "SpinOrbitalMP2.h"

#include <unsupported/Eigen/CXX11/Tensor>
#include <cmath>
#include <stdexcept>

namespace HartreeFock {

    class CISDCorrection
    {
    public:
        static constexpr double defaultMinimumGap = 1e-8;

        struct Result
        {
            // All energies are in Hartree.
            double cisEnergy = 0.;
            double direct = 0.;
            double indirect = 0.;

            double correction() const noexcept
            {
                return direct + indirect;
            }

            double correctedEnergy() const noexcept
            {
                return cisEnergy + correction();
            }
        };

        explicit CISDCorrection(SpinOrbitalMP2& mp2)
            : m_mp2(mp2)
        {
            buildIntermediates();
        }

        const Eigen::MatrixXd& intermediateA() const
        {
            return m_A;
        }

        const Eigen::MatrixXd& intermediateB() const
        {
            return m_B;
        }

        Eigen::MatrixXd computeC(Eigen::Ref<const Eigen::MatrixXd> x) const
        {
            const auto& space = m_mp2.space();
            auto& eri = m_mp2.integrals();

            const int no = space.numberOfOccupied();
            const int nv = space.numberOfVirtual();

            if (x.rows() != no || x.cols() != nv || !x.allFinite())
                throw std::invalid_argument("Invalid CIS amplitudes");

            Eigen::MatrixXd C = Eigen::MatrixXd::Zero(no, nv);

            for (int j = 0; j < no; ++j)
                for (int b = 0; b < nv; ++b)
                {
                    const double amplitude = x(j, b);

                    if (amplitude == 0.)
                        continue;

                    const auto& J = space.occupied(j);
                    const auto& B = space.virtualOrbital(b);

                    for (int c = 0; c < nv; ++c)
                    {
                        const auto& V = space.virtualOrbital(c);

                        for (int k = 0; k < no; ++k)
                            C(k, c) += amplitude * eri.antisymmetrized(J, space.occupied(k), B, V);
                    }
                }

            if (!C.allFinite())
                throw std::runtime_error("Non-finite CIS(D) intermediate C");

            return C;
        }

        Eigen::MatrixXd computeV(Eigen::Ref<const Eigen::MatrixXd> x) const
        {
            const auto C = computeC(x);

            const auto& t = m_mp2.amplitudes();

            const int no = m_mp2.space().numberOfOccupied();
            const int nv = m_mp2.space().numberOfVirtual();

            Eigen::MatrixXd V = x * m_A.transpose() + m_B * x;

            for (int c = 0; c < nv; ++c)
                for (int a = 0; a < nv; ++a)
                    for (int k = 0; k < no; ++k)
                    {
                        const double w = C(k, c);

                        if (w == 0.)
                            continue;

                        for (int i = 0; i < no; ++i)
                            V(i, a) += w * t(i, k, a, c);
                    }

            if (!V.allFinite())
                throw std::runtime_error("Non-finite CIS(D) intermediate V");

            return V;
        }

        double computeIndirect(Eigen::Ref<const Eigen::MatrixXd> x) const
        {
            const auto V = computeV(x);

            // Frobenius inner product
            const double energy = x.cwiseProduct(V).sum();

            if (!std::isfinite(energy))
                throw std::runtime_error("Non-finite indirect CIS(D) correction");

            return energy;
        }

        Eigen::Tensor<double, 4> computeU(Eigen::Ref<const Eigen::MatrixXd> x) const
        {
            const auto& space = m_mp2.space();
            auto& g = m_mp2.integrals();

            const int no = space.numberOfOccupied();
            const int nv = space.numberOfVirtual();

            if (x.rows() != no || x.cols() != nv || !x.allFinite())
                throw std::invalid_argument("Invalid CIS amplitudes");

            Eigen::Tensor<double, 4> u(no, no, nv, nv);
            u.setZero();

            for (int i = 0; i < no; ++i)
                for (int j = i + 1; j < no; ++j)
                    for (int a = 0; a < nv; ++a)
                        for (int b = a + 1; b < nv; ++b)
                        {
                            const auto& I = space.occupied(i);
                            const auto& J = space.occupied(j);
                            const auto& A = space.virtualOrbital(a);
                            const auto& B = space.virtualOrbital(b);

                            double value = 0.;

                            for (int c = 0; c < nv; ++c)
                            {
                                const auto& C = space.virtualOrbital(c);

                                value += g.antisymmetrized(A, B, C, J) * x(i, c) - g.antisymmetrized(A, B, C, I) * x(j, c);
                            }

                            for (int k = 0; k < no; ++k)
                            {
                                const auto& K = space.occupied(k);

                                value += g.antisymmetrized(K, A, I, J) * x(k, b) - g.antisymmetrized(K, B, I, J) * x(k, a);
                            }

                            if (!std::isfinite(value))
                                throw std::runtime_error(
                                    "Non-finite CIS(D) coupling");

                            u(i, j, a, b) = value;
                            u(j, i, a, b) = -value;
                            u(i, j, b, a) = -value;
                            u(j, i, b, a) = value;
                        }

            return u;
        }

        double computeDirect(double omega, const Eigen::Tensor<double, 4>& u, double minimumGap = defaultMinimumGap) const
        {
            const auto& space = m_mp2.space();

            const int no = space.numberOfOccupied();
            const int nv = space.numberOfVirtual();

            validateEnergyInputs(omega, minimumGap);

            if (u.dimension(0) != no || u.dimension(1) != no || u.dimension(2) != nv || u.dimension(3) != nv)
                throw std::invalid_argument("Invalid CIS(D) tensor dimensions");

            double energy = 0.;

            // Each distinct double excitation is counted once.
            for (int i = 0; i < no; ++i)
                for (int j = i + 1; j < no; ++j)
                    for (int a = 0; a < nv; ++a)
                        for (int b = a + 1; b < nv; ++b)
                        {
                            const double value = u(i, j, a, b);

                            if (value == 0.)
                                continue;

                            const double d = space.virtualEnergy(a) + space.virtualEnergy(b) - space.occupiedEnergy(i) - space.occupiedEnergy(j) - omega;

                            if (!std::isfinite(d) || std::abs(d) <= minimumGap)
                                throw std::domain_error("Invalid or near-zero CIS(D) denominator");

                            energy -= value * value / d;
                        }

            if (!std::isfinite(energy))
                throw std::runtime_error("Non-finite direct CIS(D) correction");

            return energy;
        }

        Result compute(double omega, Eigen::Ref<const Eigen::MatrixXd> x, double minimumGap = defaultMinimumGap) const
        {
            validateEnergyInputs(omega, minimumGap);

            if (!x.allFinite() || std::abs(x.squaredNorm() - 1.) > 1e-10)
                throw std::invalid_argument("Expected normalized CIS amplitudes");

            const double direct = computeDirect(omega, computeU(x), minimumGap);
            const double indirect = computeIndirect(x);

            const Result result{ omega, direct, indirect };

            const double energy = result.correctedEnergy();

            if (!std::isfinite(energy) || energy <= 0.)
                throw std::domain_error("Invalid CIS(D) excitation energy");

            return result;
        }

    private:
        static void validateEnergyInputs(double omega, double minimumGap)
        {
            if (!std::isfinite(omega) || omega <= 0. || !std::isfinite(minimumGap) || minimumGap < 0.)
                throw std::invalid_argument("Invalid CIS(D) energy or gap");
        }

        void buildIntermediates()
        {
            const auto& space = m_mp2.space();
            const auto& t = m_mp2.amplitudes();

            auto& eri = m_mp2.integrals();

            const int no = space.numberOfOccupied();
            const int nv = space.numberOfVirtual();

            m_A.setZero(nv, nv);
            m_B.setZero(no, no);

            for (int j = 0; j < no; ++j)
                for (int k = 0; k < no; ++k)
                    for (int b = 0; b < nv; ++b)
                        for (int c = 0; c < nv; ++c)
                        {
                            const double w = 0.5 * eri.antisymmetrized(
                                space.occupied(j),
                                space.occupied(k),
                                space.virtualOrbital(b),
                                space.virtualOrbital(c));

                            if (w == 0.)
                                continue;

                            for (int a = 0; a < nv; ++a)
                                m_A(a, b) += w * t(j, k, c, a);
                            for (int i = 0; i < no; ++i)
                                m_B(i, j) += w * t(i, k, c, b);
                        }

            if (!m_A.allFinite() || !m_B.allFinite())
                throw std::runtime_error("Non-finite CIS(D) intermediates");
        }

        SpinOrbitalMP2& m_mp2;

        Eigen::MatrixXd m_A;
        Eigen::MatrixXd m_B;
    };

}
