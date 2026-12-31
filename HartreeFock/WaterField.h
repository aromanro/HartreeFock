#pragma once
#include "Anharmonic.h"
#include "Constants.h"
#include <cmath>
#include <iosfwd>
#include <map>
#include <array>

namespace HartreeFock::water {
    // O at the origin, H atoms at (+/- x, y, 0), in bohr.
    struct Geometry {
        double x, y;
        double bond() const { return std::hypot(x,y)*Bohr; }
        double angle() const { return 360.*std::atan2(x,y)/std::acos(-1.); }
        Eigen::VectorXd coordinates() const {
            Eigen::VectorXd q(9);
            q<<0.,0.,0.,x,y,0.,-x,y,0.;
            return q;
        }
    };

    Geometry optimize(const SurfaceSpec&, Geometry start, const std::atomic_bool* cancel,
                      std::ostream* trace=nullptr);

    // Taylor coefficients in the frame with H-H parallel to x. The
    // coordinate triple is half separation, altitude, H midpoint offset.
    using Index=std::array<int,3>;
    using Polynomial=std::map<Index,double>;
    struct Grid {
        Geometry origin;
        std::string basis;
        bool correction=false;
        std::array<Polynomial,3> field; // E, mu_x, mu_y in atomic units
        bool extrapolated=true;
    };
    Grid sample(const SurfaceSpec&, Geometry, const std::string& basis,bool correction,
                const std::atomic_bool* cancel=nullptr,Grid* fine=nullptr,std::ostream* trace=nullptr);
    void save(const Grid&,std::ostream&);
    Grid load(std::istream&,bool correction);
    struct Model {
        Geometry geometry;
        NormalModes modes;
        AnharmonicField field;
        double energy, dipole;
    };
    // Optional O,H,H isotope masses in u. Rebuild the mass-weighted
    // normal coordinates and tensors on the same electronic surface.
    Model assemble(const SurfaceSpec&,const Grid& mp,const Grid* delta=nullptr,
                   const Eigen::VectorXd& massesU={});
}
