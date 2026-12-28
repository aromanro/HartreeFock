#pragma once

#include "SpinOrbital.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include "ElectronicSpectrum.h"
#include "IntegralsRepository.h"

#include <optional>
#include <stdexcept>

namespace HartreeFock {

    class MOIntegrals
    {
        using Repository = GaussianIntegrals::MolecularOrbitalsIntegralsRepository;

    public:
        explicit MOIntegrals(const RestrictedHartreeFock& hf, const Repository* spatial = nullptr)
            : alpha(hf.C), beta(hf.C), aa(spatial ? *spatial : Repository(hf.integralsRepository))
        {
            Spectral::ElectronicSpectrum::captureReference(hf);

            validateCoefficients(alpha, hf.numberOfOrbitals);
            if (spatial && !aa.matchesRestricted(hf.integralsRepository, hf.C))
                throw std::invalid_argument("Molecular integrals do not match the restricted reference");
        }

        explicit MOIntegrals(const UnrestrictedHartreeFock& hf)
            : alpha(hf.Cplus), beta(hf.Cminus), aa(hf.integralsRepository)
        {
            Spectral::ElectronicSpectrum::captureReference(hf);

            validateCoefficients(alpha, hf.numberOfOrbitals);
            validateCoefficients(beta, hf.numberOfOrbitals);

            bb.emplace(hf.integralsRepository);
            ab.emplace(hf.integralsRepository, beta);
        }

        bool belongsTo(const UnrestrictedHartreeFock& hf) const noexcept
        {
            return bb && ab && &alpha == &hf.Cplus && &beta == &hf.Cminus;
        }

        double get(Spin left, int p, int q, Spin right, int r, int s)
        {
            validateIndices(p, q, r, s);

            return getUnchecked(left, p, q, right, r, s);
        }

        double antisymmetrized(const SpinOrbital& p, const SpinOrbital& q, const SpinOrbital& r, const SpinOrbital& s)
        {
            validateIndices(p.mo, q.mo, r.mo, s.mo);
            
            if (p == q || r == s)
                return 0.;
            
            double result = 0.;

            // Direct contribution: (pr|qs)
            if (p.spin == r.spin && q.spin == s.spin)
                result = getUnchecked(p.spin, p.mo, r.mo, q.spin, q.mo, s.mo);

            // Exchange contribution: -(ps|qr)
            if (p.spin == s.spin && q.spin == r.spin)
                result -= getUnchecked(p.spin, p.mo, s.mo, q.spin, q.mo, r.mo);

            return result;
        }

    private:

        static void validateCoefficients(const Eigen::MatrixXd& C, int n)
        {
            if (C.rows() != n || C.cols() != n || !C.allFinite())
                throw std::logic_error("Invalid molecular orbital coefficients");
        }

        void validateIndices(int p, int q, int r, int s) const
        {
            const auto n = alpha.cols();

            if (p < 0 || p >= n || q < 0 || q >= n ||
                r < 0 || r >= n || s < 0 || s >= n)
                throw std::out_of_range("Invalid MO integral index");
        }

        double getUnchecked(Spin left, int p, int q, Spin right, int r, int s)
        {
            if (!bb || (left == Spin::Alpha && right == Spin::Alpha))
                return aa.getElectronElectron(p, q, r, s, alpha);

            if (left == Spin::Beta && right == Spin::Beta)
                return bb->getElectronElectron(p, q, r, s, beta);

            if (left == Spin::Alpha && right == Spin::Beta)
                return ab->getElectronElectron(p, q, r, s, alpha);

            return ab->getElectronElectron(r, s, p, q, alpha);
        }

        const Eigen::MatrixXd& alpha;
        const Eigen::MatrixXd& beta;

        Repository aa;

        std::optional<Repository> bb;
        std::optional<Repository> ab;
    };

}
