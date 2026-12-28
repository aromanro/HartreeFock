#pragma once

#include "BiorthogonalTransition.h"
#include <cmath>
#include <limits>
#include <stdexcept>

inline void checkBiorthogonalTransitions()
{
    using Eigen::MatrixXd;
    using HartreeFock::ComputeBiorthogonalTransitionDipole;

    const MatrixXd I = MatrixXd::Identity(5, 5);
    const MatrixXd empty(5, 0), single = I.col(0), pair = I.leftCols(2);
    MatrixXd x = 2. * I, y = -3. * I, z = I;
    x(0, 2) = x(2, 0) = 1.;
    y(1, 3) = y(3, 1) = 1.;
    z(0, 4) = z(4, 0) = 1.;
    auto verify = [](const HartreeFock::BiorthogonalTransition& result,
                     double overlap, Vector3D<double> dipole) {
        if (!(std::abs(result.overlap - overlap) < 1.e-11 &&
              (result.dipole - dipole).Length() < 1.e-11))
            throw std::runtime_error("Incorrect projected determinant transition moment");
    };

    // Exactly one zero singular value leaves a finite cofactor. Exchanging
    // columns changes the sign even when the determinant overlap is zero.
    MatrixXd excited = pair;
    excited.col(0) = I.col(2);
    verify(ComputeBiorthogonalTransitionDipole(pair, empty, excited, empty, I, x, y, z),
        0., { -1., 0., 0. });
    excited.col(0).swap(excited.col(1));
    verify(ComputeBiorthogonalTransitionDipole(empty, pair, empty, excited, I, x, y, z),
        0., { 1., 0., 0. });
    excited(0, 1) = 1.e-14;
    verify(ComputeBiorthogonalTransitionDipole(pair, pair, excited, pair, I, x, y, z),
        -1.e-14, { 1., 0., 0. });

    // A one-body operator cannot connect determinants differing twice.
    verify(ComputeBiorthogonalTransitionDipole(pair, single, I.middleCols(2, 2), single, I, x, y, z),
        0., {});
    verify(ComputeBiorthogonalTransitionDipole(single, single, I.col(2), I.col(4), I, x, y, z),
        0., {});

    // Direct determinant expansion in an orthonormal basis. The three
    // single replacements have amplitudes .8*.8*.8, -.6*.6*.8, .6*.8*.6.
    // A reflection in the alpha occupied space changes the global sign.
    MatrixXd a = pair;
    a.col(0) = .6 * I.col(0) + .8 * I.col(2);
    a.col(1) = .8 * I.col(1) - .6 * I.col(3);
    Eigen::Matrix2d reflection;
    reflection << .6, .8, .8, -.6;
    a = (a * reflection).eval();
    const MatrixXd b = .8 * I.col(0) + .6 * I.col(4);
    const double overlap = -.384;
    const auto dipole = Vector3D<double>(.512, -.288, .288) / std::sqrt(1. - overlap * overlap);
    verify(ComputeBiorthogonalTransitionDipole(pair, single, a, b, I, x, y, z), overlap, dipole);

    // A one-electron raw moment shifts by -S_01 times the translation.
    // Projection must remove that shift even with no compensating nuclei.
    const MatrixXd displaced = .6 * single + .8 * I.col(2);
    const Vector3D<double> shift(10., -5., 3.);
    auto raw = [&](double distance, const MatrixXd& r) {
        return -single.col(0).dot((r + distance * I) * displaced.col(0));
    };
    const Vector3D<double> before(raw(0., x), raw(0., y), raw(0., z));
    const Vector3D<double> after(raw(shift.X, x), raw(shift.Y, y), raw(shift.Z, z));
    if (!((after - before + shift * .6).Length() < 1.e-12))
        throw std::runtime_error("Incorrect raw electronic moment shift");
    verify(ComputeBiorthogonalTransitionDipole(single, empty, displaced, empty, I,
        x + shift.X * I, y + shift.Y * I, z + shift.Z * I), .6, { -1., 0., 0. });

    // Change to a nonorthogonal AO basis, translate the origin and introduce
    // small normalization drift. The projected moment must remain unchanged.
    MatrixXd shear = MatrixXd::Zero(5, 5);
    shear(0, 2) = .3;
    shear(1, 3) = -.2;
    shear(0, 4) = .1;
    const MatrixXd basis = I + shear, inverse = I - shear; // shear squared is zero
    const MatrixXd S = basis.transpose() * basis;
    verify(ComputeBiorthogonalTransitionDipole(inverse * pair, inverse * single,
        (1. + 1.e-9) * inverse * a, inverse * b, S,
        basis.transpose() * x * basis + 15. * S, basis.transpose() * y * basis - 8. * S,
        basis.transpose() * z * basis + 3. * S), overlap, dipole);

    auto rejected = [](auto&& calculate) {
        try { calculate(); }
        catch (const std::invalid_argument&) { return; }
        catch (const std::runtime_error&) { return; }
        throw std::runtime_error("Invalid biorthogonal transition was accepted");
    };
    rejected([&] { ComputeBiorthogonalTransitionDipole(pair, empty, pair * reflection, empty, I, x, y, z); });
    rejected([&] { ComputeBiorthogonalTransitionDipole(single, empty, single + 1.e-7 * I.col(1), empty, I, x, y, z); });
    rejected([&] { ComputeBiorthogonalTransitionDipole(pair, empty, single, single, I, x, y, z); });
    rejected([&] { ComputeBiorthogonalTransitionDipole(pair, empty, a * 2., empty, I, x, y, z); });
    rejected([&] { ComputeBiorthogonalTransitionDipole(pair, empty, a, empty, I, x, y, z.topRows(3)); });
    y(0, 0) = std::numeric_limits<double>::quiet_NaN();
    rejected([&] { ComputeBiorthogonalTransitionDipole(pair, empty, a, empty, I, x, y, z); });
}
