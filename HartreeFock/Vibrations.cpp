#include "Vibrations.h"
#include "Molecule.h"
#include <Eigen/Eigenvalues>
#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <stdexcept>

namespace HartreeFock {
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    using Eigen::Vector3d;
    using Spectral::wavenumberPerHartree;

    VectorXd IsotopeMasses(const Systems::Molecule& molecule)
    {
        // Most abundant neutral isotope (98Tc for technetium), indexed by Z.
        // NIST https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=&ascii=html&isotype=some
        static constexpr double mass[] = {
            0., 1.00782503223, 4.00260325413,
            7.0160034366, 9.012183065, 11.00930536, 12., 14.00307400443, 15.99491461957, 18.99840316273, 19.9924401762,
            22.9897692820, 23.985041697, 26.98153853, 27.97692653465, 30.97376199842, 31.9720711744, 34.968852682, 39.9623831237,
            38.9637064864, 39.962590863, 44.95590828, 47.94794198, 50.94395704, 51.94050623, 54.93804391, 55.93493633,
            58.93319429, 57.93534241, 62.92959772, 63.92914201, 68.9255735, 73.921177761, 74.92159457, 79.9165218,
            78.9183376, 83.9114977282, 84.9117897379, 87.9056125, 88.9058403, 89.9046977, 92.9063730, 97.90540482,
            97.9072124, 101.9043441, 102.9054980, 105.9034804, 106.9050916, 113.90336509, 114.903878776, 119.90220163,
            120.9038120, 129.906222748, 126.9044719, 131.9041550856, 132.9054519610, 137.90524700, 138.9063563
        };
        VectorXd result(molecule.atoms.size());
        for (Eigen::Index i = 0; i < result.size(); ++i) {
            const auto z = molecule.atoms[i].Z;
            if (!z || z >= std::size(mass))
                throw std::invalid_argument("No isotope mass for this atom. Supply masses explicitly.");
            result[i] = mass[z];
        }
        return result;
    }

    NormalModes AnalyzeVibrations(const Systems::Molecule& molecule, const MatrixXd& hessian,
        const MatrixXd& dipoleJacobian, const VectorXd& massesU, double linearityTolerance, double marginalCm)
    {
        const Eigen::Index n = molecule.atoms.size(), d = 3 * n;
        if (!n || hessian.rows() != d || hessian.cols() != d || !hessian.allFinite() ||
            (hessian - hessian.transpose()).cwiseAbs().maxCoeff() > 1.e-5)
            throw std::invalid_argument("Expected a finite symmetric 3N by 3N Hessian.");
        if (dipoleJacobian.size() && (dipoleJacobian.rows() != 3 || dipoleJacobian.cols() != d ||
            !dipoleJacobian.allFinite()))
            throw std::invalid_argument("Expected a finite 3 by 3N dipole Jacobian.");
        if (!(linearityTolerance > 0. && linearityTolerance < 1. && marginalCm >= 0. && std::isfinite(marginalCm)))
            throw std::invalid_argument("Invalid linearity or frequency tolerance.");

        NormalModes result;
        result.massesU = massesU.size() ? massesU : IsotopeMasses(molecule);
        const VectorXd mass = ElectronMassesPerU * result.massesU;
        if (mass.size() != n || !std::isfinite(mass.sum()) || !(mass.minCoeff() > 0.))
            throw std::invalid_argument("Specify a finite positive isotope mass for every atom.");
        MatrixXd positions(3,n);
        for (Eigen::Index i = 0; i < n; ++i) {
            const auto& r = molecule.atoms[i].position;
            positions.col(i) << r.X, r.Y, r.Z;
        }
        result.centerBohr = (positions * mass) / mass.sum();
        positions.colwise() -= result.centerBohr;
        if (!positions.allFinite()) throw std::invalid_argument("Invalid nuclear coordinates.");

        MatrixXd rigid(d,6);
        VectorXd invRoot(d);
        for (Eigen::Index i = 0; i < n; ++i) {
            const double root = std::sqrt(mass[i]);
            invRoot.segment<3>(3*i).setConstant(1. / root);
            rigid.block<3,3>(3*i,0) = root * Eigen::Matrix3d::Identity();
            const Vector3d r = positions.col(i);
            for (int a = 0; a < 3; ++a)
                rigid.block<3,1>(3*i,3+a) = root * Vector3d::Unit(a).cross(r);
        }
        rigid.leftCols(3) /= std::sqrt(mass.sum());
        // The rotation block's Gram matrix is exactly the inertia tensor.
        // Scale all three rotations together so a near-null axis stays small.
        if (n > 1) {
            const Eigen::Matrix3d inertia = rigid.rightCols(3).transpose() * rigid.rightCols(3);
            if (!inertia.allFinite() || !(inertia.trace() > 0.))
                throw std::invalid_argument("Degenerate geometry for normal mode analysis.");
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(inertia);
            if (eig.info() != Eigen::Success) throw std::runtime_error("Inertia diagonalization failed.");
            result.moments = eig.eigenvalues();
            result.axes = eig.eigenvectors();
            if (result.axes.determinant() < 0.) result.axes.col(2) *= -1.;
            rigid.rightCols(3) /= std::sqrt(result.moments[2]);
        }
        Eigen::JacobiSVD<MatrixXd, Eigen::ComputeFullU> svd(rigid);
        if (svd.info() != Eigen::Success) throw std::runtime_error("Rigid coordinate projection failed.");
        svd.setThreshold(linearityTolerance);
        result.rigidRank = static_cast<int>(svd.rank());
        if (n > 1) {
            const double ratio = svd.singularValues()[5] / svd.singularValues()[0];
            result.borderlineLinear = ratio >= 0.1 * linearityTolerance && ratio <= 10. * linearityTolerance;
            auto& I = result.moments;
            const double tol = 1.e-7 * I[2];
            if (result.rigidRank == 5) {
                result.rotor = Rotor::Linear;
                I[0] = 0.;
                I[1] = I[2] = .5 * (I[1] + I[2]);
            } else if (result.rigidRank != 6 || I[0] <= 0.) {
                throw std::runtime_error("Inconsistent inertia and rigid mode rank.");
            } else if (I[2] - I[0] < tol) result.rotor = Rotor::Spherical;
            else if (I[2] - I[1] < tol) result.rotor = Rotor::Prolate;
            else if (I[1] - I[0] < tol) result.rotor = Rotor::Oblate;
            else result.rotor = Rotor::Asymmetric;
            for (int i = 0; i < 3; ++i)
                if (I[i] > 0.) result.rotationalCm[i] = wavenumberPerHartree / (2. * I[i]);
        }

        const Eigen::Index count = d - result.rigidRank;
        result.modes.resize(d,count);
        if (count) {
            const auto U = svd.matrixU().rightCols(count);
            const MatrixXd cartesian = invRoot.asDiagonal() * U;
            const MatrixXd projected = cartesian.transpose() * (.5 * (hessian + hessian.transpose())) * cartesian;
            Eigen::SelfAdjointEigenSolver<MatrixXd> eig(projected);
            if (eig.info() != Eigen::Success || !eig.eigenvalues().allFinite())
                throw std::runtime_error("Internal Hessian diagonalization failed.");
            result.modes = U * eig.eigenvectors();
            result.frequenciesCm.resize(count);
            for (Eigen::Index i = 0; i < count; ++i) {
                const double lambda = eig.eigenvalues()[i];
                const double omega = std::copysign(std::sqrt(std::abs(lambda)), lambda);
                const double nu = result.frequenciesCm[i] = omega * wavenumberPerHartree;
                if (omega > 0.) result.zpeHartree += .5 * omega;
                if (std::abs(nu) <= marginalCm) ++result.marginal;
                else if (nu < 0.) ++result.imaginary;
            }
        }
        result.cartesianModes = invRoot.asDiagonal() * result.modes;
        if (dipoleJacobian.size()) {
            result.dipoleDerivatives = dipoleJacobian * result.cartesianModes;
            result.intensities = result.dipoleDerivatives.colwise().squaredNorm().transpose();
            if (!result.intensities.allFinite()) throw std::runtime_error("Non-finite IR intensities.");
        }
        return result;
    }

    namespace {
        void checkCancel(const std::atomic_bool* cancel)
        {
            if (cancel && *cancel) throw std::runtime_error("IR calculation cancelled.");
        }

        void checkIR(const NormalModes& m, double temperatureK)
        {
            const auto count = m.frequenciesCm.size();
            if (m.intensities.size() != count || m.dipoleDerivatives.cols() != count ||
                (count && m.dipoleDerivatives.rows() != 3) || !m.intensities.allFinite() ||
                !m.dipoleDerivatives.allFinite() || !m.frequenciesCm.allFinite() || !std::isfinite(temperatureK))
                throw std::invalid_argument("IR requires a dipole Jacobian, finite frequencies and temperature.");
            if (m.imaginary || m.marginal || m.borderlineLinear || (count && m.frequenciesCm.minCoeff() <= 0.))
                throw std::invalid_argument("Resolve imaginary or marginal modes and uncertain linearity before assigning a spectrum.");
        }

        // <J K, 1 q | J+d K+q> in the Condon-Shortley convention. Summing
        // over space-fixed polarizations and final M gives the squared body
        // amplitude per populated initial M. This counts 2J+1 only once.
        double coupling(int J, int K, int q, int d)
        {
            if (std::abs(K+q) > J+d || (!J && !d)) return 0.;
            const double j = J, k = K, g = 2.*j+1.;
            if (d == 1) {
                if (!q) return std::sqrt(((j+1.)*(j+1.) - k*k) / ((j+1.)*g));
                return std::sqrt((j+1.+q*k)*(j+2.+q*k)/(2.*(j+1.)*g));
            }
            if (d == -1) {
                if (!q) return -std::sqrt((j*j - k*k) / (j*g));
                return std::sqrt((j-q*k)*(j-1.-q*k)/(2.*j*g));
            }
            if (!q) return k / std::sqrt(j*(j+1.));
            return -q * std::sqrt((j-q*k)*(j+1.+q*k)/(2.*j*(j+1.)));
        }

        struct RotorBlock {
            VectorXd energies;
            MatrixXd vectors;
        };

        RotorBlock rotorBlock(const Vector3d& abc, int J)
        {
            // Quantize along a. The b and c axes act as the x and y axes.
            const double jj = J*(J+1.);
            MatrixXd h = MatrixXd::Zero(2*J+1,2*J+1);
            for (int k = -J; k <= J; ++k) {
                h(k+J,k+J) = abc[0]*k*k + .5*(abc[1]+abc[2])*(jj-k*k);
                if (k+2 <= J)
                    h(k+J+2,k+J) = .25*(abc[1]-abc[2]) * std::sqrt((jj-k*(k+1.))*(jj-(k+1.)*(k+2.)));
            }
            Eigen::SelfAdjointEigenSolver<MatrixXd> eig(h);
            if (eig.info() != Eigen::Success) throw std::runtime_error("Rotor diagonalization failed.");
            return {eig.eigenvalues(),eig.eigenvectors()};
        }

        // Transform the three body dipole components between the two
        // K-mixed rotor bases. The c component is purely imaginary.
        MatrixXd topStrengths(const RotorBlock& lower, const RotorBlock& upper, int J, int d, const Vector3d& mu)
        {
            MatrixXd re = MatrixXd::Zero(upper.energies.size(),lower.energies.size());
            MatrixXd im = re;
            for (int k = -J; k <= J; ++k) {
                for (int q = -1; q <= 1; ++q) {
                    const double c = coupling(J,k,q,d);
                    if (c == 0.) continue;
                    const int row = J+d+k+q, col = J+k;
                    if (!q) re(row,col) = mu[0]*c;
                    else {
                        re(row,col) = -q*mu[1]*c/std::sqrt(2.);
                        im(row,col) = -mu[2]*c/std::sqrt(2.);
                    }
                }
            }
            const MatrixXd x = upper.vectors.transpose() * re * lower.vectors;
            const MatrixXd y = upper.vectors.transpose() * im * lower.vectors;
            return (x.array().square() + y.array().square()).matrix();
        }
    }

    std::vector<RotationalLine> RotationalBands(const NormalModes& m, double temperatureK,
        const std::atomic_bool* cancel, double evenSpinWeight, double oddSpinWeight)
    {
        checkCancel(cancel);
        checkIR(m,temperatureK);
        if (temperatureK < 0. || !std::isfinite(evenSpinWeight + oddSpinWeight) ||
            evenSpinWeight < 0. || oddSpinWeight < 0. || evenSpinWeight + oddSpinWeight == 0.)
            throw std::invalid_argument("Invalid rotor temperature or spin weights.");
        if (m.rotor == Rotor::Atom) return {};
        const bool linear = m.rotor == Rotor::Linear;
        const auto& abc = m.rotationalCm;
        if (!abc.allFinite() || abc[2] <= 0. || abc[1] < abc[2] || (!linear && abc[0] < abc[1]))
            throw std::invalid_argument("Invalid principal rotational constants.");
        if (!linear && (evenSpinWeight != 1. || oddSpinWeight != 1.))
            throw std::invalid_argument("Even and odd spin weights require a linear rotor.");
        const double kT = temperatureK * BoltzmannHartreePerK * wavenumberPerHartree;
        // For an odd-J species measure energies from J=1. The lowest allowed
        // shell must survive even at temperatures where exp(-2B/kT) vanishes.
        const int firstJ = evenSpinWeight == 0. ? 1 : 0;
        const double minJJ = firstJ*(firstJ+1.);
        const double minPopulation = firstJ ? 3.*oddSpinWeight : evenSpinWeight;
        // Bound each omitted J shell by degeneracy times the Boltzmann
        // factor for the smallest constant. The ratios decrease with J.
        int last = firstJ;
        if (kT > 0.) {
            const double b = abc[2] / kT;
            for (;; ++last) {
                if (last > (linear ? 100000 : 96))
                    throw std::length_error("Rotor population exceeds the J limit. Lower the temperature or use harmonic sticks.");
                const double j = last + 1.;
                const double g = 2.*j + 1., r = (g+2.) / g;
                const double ratio = (linear ? r : r*r) * std::exp(-2.*b*(j+1.));
                const double first = (linear ? g : g*g) * (std::max)(evenSpinWeight,oddSpinWeight) *
                    std::exp(-b*(j*(j+1.)-minJJ));
                if (ratio < 1. && first < 1.e-10 * minPopulation * (1.-ratio)) break;
            }
        }

        std::vector<RotationalLine> lines;
        double partition = 0.;
        MatrixXd body = m.axes.transpose() * m.dipoleDerivatives;
        if (linear) {
            // Infer vibrational symmetry from displacements, independently of
            // the dipole Jacobian. A noisy transverse derivative of a stretch
            // must never create a perpendicular band or a forbidden Q branch.
            if (m.modes.cols() != body.cols() || !m.modes.rows() || m.modes.rows()%3 || !m.modes.allFinite())
                throw std::invalid_argument("Linear rotor bands require mass-weighted Cartesian modes.");
            for (Eigen::Index k = 0; k < body.cols(); ++k) {
                const Eigen::Map<const MatrixXd> mode(m.modes.col(k).data(),3,m.modes.rows()/3);
                const MatrixXd components = m.axes.transpose()*mode;
                if (mode.cols() == 2 || components.bottomRows(2).squaredNorm() < 1.e-10)
                    body.col(k).tail<2>().setZero();
                else if (components.row(0).squaredNorm() < 1.e-10)
                    body(0,k) = 0.;
            }
        }
        RotorBlock before, current, next;
        if (!linear) current = rotorBlock(abc,0);
        for (int J = firstJ; J <= last; ++J) {
            checkCancel(cancel);
            const double jj = J*(J+1.);
            if (!linear) next = rotorBlock(abc,J+1);
            const auto population = [&](double energy) {
                const double spin = J%2 ? oddSpinWeight : evenSpinWeight;
                return (2.*J+1.) * spin * (kT > 0. ? std::exp(-energy/kT) : 1.);
            };
            const double p = linear ? population(abc[1]*(jj-minJJ)) : 0.;
            if (linear) partition += p;
            else for (double energy : current.energies) partition += population(energy);
            for (int mode = 0; mode < m.frequenciesCm.size(); ++mode) {
                const double nu = m.frequenciesCm[mode];
                if (nu <= 0. || m.intensities[mode] <= 0.) continue;
                const Vector3d mu = body.col(mode);
                for (int d = -1; d <= 1; ++d) {
                    const int upperJ = J+d;
                    if (upperJ < 0 || (!J && !upperJ)) continue;
                    if (linear) {
                        for (int l = 0; l <= 1; ++l) {
                            // Parallel Sigma-Sigma and perpendicular Pi-Sigma.
                            const double intensity = l ? mu.tail<2>().squaredNorm() : mu[0]*mu[0];
                            const double c = coupling(J,0,l,d);
                            const double nuLine = nu + abc[1]*(upperJ*(upperJ+1.) - l*l - jj);
                            if (nuLine > 0. && p*intensity*c*c > 0.)
                                lines.push_back({mode,J,upperJ,0,l,nuLine,p*intensity*c*c});
                        }
                    } else {
                        const auto& upper = d < 0 ? before : (d ? next : current);
                        const auto strengths = topStrengths(current,upper,J,d,mu);
                        for (int a = 0; a < strengths.cols(); ++a) {
                            const double prob = population(current.energies[a]);
                            for (int b = 0; b < strengths.rows(); ++b) {
                                const double nuLine = nu + upper.energies[b] - current.energies[a];
                                if (nuLine > 0. && strengths(b,a) > 1.e-24 * m.intensities[mode] && prob > 0.)
                                    lines.push_back({mode,J,upperJ,a,b,nuLine,prob*strengths(b,a)});
                            }
                        }
                    }
                }
            }
            before = std::move(current);
            current = std::move(next);
        }
        if (!(partition > 0. && std::isfinite(partition))) throw std::runtime_error("Invalid rotor partition sum.");
        for (auto& line : lines) line.weight /= partition;
        return lines;
    }

    std::vector<Spectral::WeightedLine> InfraredLines(const NormalModes& m, double temperatureK,
        const std::atomic_bool* cancel)
    {
        checkCancel(cancel);
        checkIR(m,temperatureK);
        std::vector<Spectral::WeightedLine> lines;
        if (temperatureK < 0.) {
            for (int k = 0; k < m.frequenciesCm.size(); ++k)
                if (m.frequenciesCm[k] > 0.)
                    lines.push_back({m.frequenciesCm[k] / wavenumberPerHartree,m.intensities[k]});
        } else {
            for (const auto& line : RotationalBands(m,temperatureK,cancel))
                lines.push_back({line.wavenumberCm / wavenumberPerHartree,line.weight});
        }
        return lines;
    }
}
