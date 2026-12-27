#pragma once

#include "SpinOrbitalSpace.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "UnrestrictedConfigurationInteractionSingles.h"

#include <cmath>
#include <stdexcept>
#include <vector>

namespace HartreeFock {

    class CISAmplitudeMap
    {
    public:
        CISAmplitudeMap(const SpinOrbitalSpace& space, const RestrictedConfigurationIInteractionSingles& cis)
            : no(space.numberOfOccupied()), nv(space.numberOfVirtual()), scale(1. / std::sqrt(2.))
        {
            for (const auto& [i, a] : cis.getSpatialExcitations())
            {
                add(space, Spin::Alpha, i, a);
                add(space, Spin::Beta, i, a);

                ++rows;
            }
        }

        CISAmplitudeMap(const SpinOrbitalSpace& space, const UnrestrictedConfigurationInteractionSingles& cis)
            : no(space.numberOfOccupied()), nv(space.numberOfVirtual()), scale(1.)
        {
            for (const auto& ex : cis.getExcitations())
            {
                add(space, ex.spin, ex.i, ex.a);

                ++rows;
            }
        }

        Eigen::MatrixXd expand(Eigen::Ref<const Eigen::VectorXd> x) const
        {
            if (x.size() != rows || !x.allFinite() || std::abs(x.squaredNorm() - 1.) > 1e-10)
                throw std::invalid_argument("Invalid CIS eigenvector");

            Eigen::MatrixXd b = Eigen::MatrixXd::Zero(no, nv);

            for (const auto& e : entries)
                b(e.i, e.a) = scale * x(e.row);

            return b;
        }

    private:
        struct Entry
        {
            int i;
            int a;
            Eigen::Index row;
        };

        void add(const SpinOrbitalSpace& space, Spin spin, int i, int a)
        {
            const auto I = space.locate({ spin, i });
            const auto A = space.locate({ spin, a });

            if (!I.occupied || A.occupied)
                throw std::logic_error("Invalid CIS excitation");

            entries.push_back({ I.index, A.index, rows });
        }

        int no;
        int nv;

        double scale;

        Eigen::Index rows = 0;

        std::vector<Entry> entries;
    };

}
