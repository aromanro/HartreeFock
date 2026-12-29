#include "Vibrations.h"
#include "Molecule.h"
#include <Eigen/Eigenvalues>
#include <Eigen/SVD>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>

namespace HartreeFock {
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    using Eigen::Vector3d;
    using Spectral::wavenumberPerHartree;

    namespace {
        int pairExchangeAxis(const Systems::Molecule& molecule, const MatrixXd& centered,
            const NormalModes& m)
        {
            // A proper C2 operation exchanging just two nuclei of a rigid
            // asymmetric top must be about a principal axis through the COM.
            // All other nuclei must lie on that axis. Allow small geometry
            // optimization residuals, but never infer isotopes from Z alone.
            const double tolerance = 1.e-5 * (std::max)(1.,centered.colwise().norm().maxCoeff());
            int match = -1;
            for (int a = 0; a < 3; ++a) {
                const Vector3d axis = m.axes.col(a);
                const Eigen::Matrix3d halfTurn = 2.*axis*axis.transpose() - Eigen::Matrix3d::Identity();
                Eigen::Index i = -1, j = -1;
                bool extra = false;
                for (Eigen::Index k = 0; k < centered.cols(); ++k) {
                    if ((halfTurn*centered.col(k)-centered.col(k)).norm() <= tolerance) continue;
                    if (i < 0) i = k;
                    else if (j < 0) j = k;
                    else { extra = true; break; }
                }
                if (extra || j < 0 || molecule.atoms[i].Z != molecule.atoms[j].Z ||
                    m.massesU[i] != m.massesU[j] ||
                    (halfTurn*centered.col(i)-centered.col(j)).norm() > tolerance) continue;
                if (match >= 0) return -1; // more than one exchange requires additional symmetry labels
                match = a;
            }
            return match;
        }
    }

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
            result.borderlineLinear = ratio >= .5 * linearityTolerance && ratio <= 2. * linearityTolerance;
            auto& I = result.moments;
            // Coordinates rounded to four decimal places can split equal
            // moments by order 1e-4. Average the equivalent moments so the
            // constants obey the same symmetry as the rotor assignment.
            constexpr double topTolerance = 2.e-4;
            if (result.rigidRank == 5) {
                result.rotor = Rotor::Linear;
                I[0] = 0.;
                I[1] = I[2] = .5 * (I[1] + I[2]);
            } else if (result.rigidRank != 6 || I[0] <= 0.) {
                throw std::runtime_error("Inconsistent inertia and rigid mode rank.");
            } else if (I[2] - I[0] < topTolerance * I[2]) {
                result.rotor = Rotor::Spherical;
                I.setConstant(I.mean());
            } else if (I[2] - I[1] < topTolerance * I[2]) {
                result.rotor = Rotor::Prolate;
                I[1] = I[2] = .5 * (I[1] + I[2]);
            } else if (I[1] - I[0] < topTolerance * I[1]) {
                result.rotor = Rotor::Oblate;
                I[0] = I[1] = .5 * (I[0] + I[1]);
            } else {
                result.rotor = Rotor::Asymmetric;
                result.exchangeAxis = pairExchangeAxis(molecule,positions,result);
            }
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
            result.intensitiesKmPerMol = IRKmPerMolFactor * result.intensities;
            if (!result.intensitiesKmPerMol.allFinite()) throw std::runtime_error("Non-finite IR intensities.");
        }
        return result;
    }

    namespace {
        void checkCancel(const std::atomic_bool* cancel)
        {
            if (cancel && *cancel) throw std::runtime_error("IR calculation cancelled.");
        }

        double checkedIRScale(const NormalModes& m, double temperatureK, IRIntensityUnit unit)
        {
            const auto count = m.frequenciesCm.size();
            if (m.intensities.size() != count || m.dipoleDerivatives.cols() != count ||
                (count && m.dipoleDerivatives.rows() != 3) || !m.intensities.allFinite() ||
                (count && m.intensities.minCoeff()<0.) || !m.dipoleDerivatives.allFinite() ||
                !m.frequenciesCm.allFinite() || !std::isfinite(temperatureK))
                throw std::invalid_argument("IR requires nonnegative intensities, a dipole Jacobian, finite frequencies and temperature.");
            if (m.imaginary || m.marginal || m.borderlineLinear || (count && m.frequenciesCm.minCoeff() <= 0.))
                throw std::invalid_argument("Resolve imaginary or marginal modes and uncertain linearity before assigning a spectrum.");
            if (unit == IRIntensityUnit::Relative) return 1.;
            if (unit != IRIntensityUnit::KmPerMol) throw std::invalid_argument("Unknown IR intensity unit.");
            if (!(IRKmPerMolFactor * m.intensities).allFinite())
                throw std::invalid_argument("IR intensities out of range for km/mol.");
            return IRKmPerMolFactor;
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
            Eigen::VectorXi parity;
            Eigen::VectorXi projections; // signed K in the axial model
        };

        RotorBlock rotorBlock(const Vector3d& abc, int J, bool axial)
        {
            // The quantization axis is the first component. C2 about this
            // axis has eigenvalue (-1)^K. Solve the two invariant subspaces
            // separately so even exactly coincident levels cannot mix.
            const double jj = J*(J+1.);
            if (axial) {
                // Keep +K and -K distinct even at an exact degeneracy. A
                // perpendicular transition has l = K' - K in this basis.
                RotorBlock block;
                const int size=2*J+1;
                block.energies.resize(size);
                block.projections.resize(size);
                block.parity=Eigen::VectorXi::Ones(size);
                const double transverse=.5*(abc[1]+abc[2]);
                for (int i=0; i<size; ++i) {
                    const int index=abc[0]>transverse ? i : size-1-i;
                    const int k=i%2 ? -(i+1)/2 : i/2;
                    block.projections[index]=k;
                    block.energies[index]=abc[0]*k*k+transverse*(jj-k*k);
                }
                return block;
            }
            std::array<Eigen::SelfAdjointEigenSolver<MatrixXd>,2> blocks;
            std::vector<std::pair<double,int>> order;
            for (int offset = 0; offset < 2; ++offset) {
                const int n = J+1-offset;
                if (!n) continue;
                VectorXd diagonal(n), offDiagonal(n-1);
                for (int i = 0; i < n; ++i) {
                    const int k = -J+offset+2*i;
                    diagonal[i] = abc[0]*k*k + .5*(abc[1]+abc[2])*(jj-k*k);
                    if (i+1 < n)
                        offDiagonal[i] = .25*(abc[1]-abc[2]) * std::sqrt((jj-k*(k+1.))*(jj-(k+1.)*(k+2.)));
                }
                auto& eig = blocks[offset];
                // Eigen's tridiagonal entry point skips the normalization
                // used by its dense solver. The rotor block is positive
                // definite for J>0, so its largest entry is on the diagonal.
                const double scale = J ? diagonal.maxCoeff() : 1.;
                eig.computeFromTridiagonal(diagonal / scale,offDiagonal / scale);
                if (eig.info() != Eigen::Success) throw std::runtime_error("Rotor diagonalization failed.");
                for (int i = 0; i < n; ++i) order.emplace_back(scale * eig.eigenvalues()[i],2*i+offset);
            }
            std::sort(order.begin(),order.end());
            const int size = 2*J+1;
            RotorBlock result{VectorXd(size),MatrixXd::Zero(size,size),Eigen::VectorXi(size),{}};
            for (int i = 0; i < size; ++i) {
                const auto [energy,index] = order[i];
                const int offset = index%2;
                result.energies[i] = energy;
                result.parity[i] = (J-offset)%2 ? -1 : 1;
                const auto column = blocks[offset].eigenvectors().col(index/2);
                for (int k = 0; k < column.size(); ++k) result.vectors(2*k+offset,i) = column[k];
            }
            return result;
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

        void validateRotor(const Vector3d& abc, bool linear, double distortion)
        {
            if (!abc.allFinite() || abc[2]<=0. || abc[1]<abc[2] ||
                (linear ? abc[0]!=0. || abc[1]!=abc[2] : abc[0]<abc[1]))
                throw std::invalid_argument(linear ? "A linear rotor requires one positive B." :
                    "A top requires rotational constants A >= B >= C > 0.");
            if (!(distortion>=0. && std::isfinite(distortion)))
                throw std::invalid_argument("Centrifugal distortion D must be finite and nonnegative.");
        }

        // The truncated quartic expansion eventually turns over. Do not
        // populate the decreasing branch or extrapolate an upper state into it.
        void checkRange(const Vector3d& abc, double distortion, double q, int last, int l=0)
        {
            const double x=last*(last+1.)-l*l;
            if (!std::isfinite(abc.maxCoeff()*x) || abc[2]-.5*std::abs(q)<=2.*distortion*x)
                throw std::invalid_argument("Rotational expansion invalid over this J range. Check B, D and q or reduce maximum lower J.");
        }

        struct EffectiveBand {
            Vector3d abc;
            double distortion, doubling, zeta;
        };
    }

    std::vector<RotationalLine> RotationalBands(const NormalModes& m, double temperatureK,
        const std::atomic_bool* cancel, double evenSpinWeight, double oddSpinWeight, IRIntensityUnit unit,
        const RotorModel& model)
    {
        checkCancel(cancel);
        const double intensityScale = checkedIRScale(m,temperatureK,unit);
        if (temperatureK < 0. || !std::isfinite(evenSpinWeight) || !std::isfinite(oddSpinWeight) ||
            evenSpinWeight < 0. || oddSpinWeight < 0. || (evenSpinWeight == 0. && oddSpinWeight == 0.))
            throw std::invalid_argument("Invalid rotor temperature or spin weights.");
        if (m.rotor == Rotor::Atom) return {};
        const bool linear = m.rotor == Rotor::Linear;
        const bool pair = m.rotor == Rotor::Asymmetric && m.exchangeAxis >= 0 && m.exchangeAxis < 3;
        const Vector3d abc=model.lower.constantsCm.value_or(m.rotationalCm);
        const double lowerD=model.lower.distortionCm;
        validateRotor(abc,linear,lowerD);
        for (const auto& entry:model.bands)
            if (entry.first<0 || entry.first>=m.frequenciesCm.size())
                throw std::invalid_argument("Upper-state override refers to a missing normal mode.");
        auto effective=[&](const RotorBand& b) {
            EffectiveBand band{b.upper.constantsCm.value_or(abc),b.upper.distortionCm,b.doublingCm,b.zeta};
            validateRotor(band.abc,linear,band.distortion);
            if (!std::isfinite(band.doubling) || (!linear && band.doubling!=0.))
                throw std::invalid_argument("A finite l-doubling q applies only to linear bending bands.");
            if (!std::isfinite(band.zeta) || (band.zeta!=0. && m.rotor!=Rotor::Prolate && m.rotor!=Rotor::Oblate))
                throw std::invalid_argument("Axial Coriolis coupling requires a symmetric top and finite zeta.");
            return band;
        };
        std::vector<EffectiveBand> bands(m.frequenciesCm.size(),effective(model.band));
        for (const auto& [mode,band]:model.bands) bands[mode]=effective(band);
        const bool axial=model.usesCoriolis(bands.size());
        if (!linear && !pair && evenSpinWeight != oddSpinWeight)
            throw std::invalid_argument("Spin weights require a linear rotor or an asymmetric top with a single equivalent pair exchanged by C2.");
        const double scale = (std::max)(evenSpinWeight,oddSpinWeight);
        const double smaller = (std::min)(evenSpinWeight,oddSpinWeight);
        if (smaller > 0. && smaller/scale < (std::numeric_limits<double>::min)())
            throw std::invalid_argument("Unresolvable spin-weight ratio. Use zero to exclude a spin species.");
        evenSpinWeight /= scale;
        oddSpinWeight /= scale;
        const double kT = temperatureK * BoltzmannHartreePerK * wavenumberPerHartree;
        // For an odd-only species the lowest populated level belongs to J=1.
        // The shifted partition must survive even as T approaches zero.
        const int firstJ = evenSpinWeight == 0. ? 1 : 0;
        const double minJJ = firstJ*(firstJ+1.);
        // Normalize to the larger of the J=0 and lowest allowed J=1
        // Boltzmann weights. Multiplying an unscaled, tiny spin weight by
        // a weak transition moment can underflow before normalization.
        const double logEven=evenSpinWeight ? std::log(evenSpinWeight) : 0.;
        const double logOdd=oddSpinWeight ? std::log(oddSpinWeight) : 0.;
        double reference=firstJ ? logOdd : logEven;
        if (kT>0. && !firstJ && oddSpinWeight>evenSpinWeight &&
            model.maxLowerJ.value_or(1)>0 && abc[2]>4.*lowerD) {
            const double lowestOdd=abc[2]+abc[pair && m.exchangeAxis==0 ? 0 : 1]-4.*lowerD;
            reference=(std::max)(reference,logOdd-lowestOdd/kT);
        }
        const double minLogPopulation=firstJ ? std::log(3.)+logOdd : reference;
        // A >= B >= C implies H >= C J^2 + B J + (A-B) K_a^2.
        // For odd-only C2(a) add A-B since |K_a| >= 1. The J=1
        // lower bound is attained in all three odd-only cases, so the
        // constant cancels after shifting. A linear rotor has B = C.
        const int limit=linear ? 100000 : 96;
        // An automatic top spectrum can have millions of components even
        // for a symmetry-forbidden mode with just roundoff in its dipole.
        // Bound the *sum* of the omitted fundamentals relative to the most
        // intense one. The explicit-J route keeps all requested bands.
        const bool automaticTop=!linear && kT>0. && !model.maxLowerJ;
        constexpr double negligible=1.e-18;
        const double bandFloor=automaticTop && m.intensities.size()
            ? negligible*m.intensities.maxCoeff()/m.intensities.size() : 0.;
        int last=model.maxLowerJ.value_or(firstJ);
        if (last<firstJ || last>limit)
            throw std::invalid_argument("Maximum lower J is out of range or excludes every allowed spin species.");
        if (kT > 0. && !model.maxLowerJ) {
            // Before turnover D X < C/2. Bound the entire admissible
            // distorted tail by replacing B,C with smaller rigid constants.
            const double reduction=lowerD ? .5*abc[2]+lowerD*minJJ : 0.;
            const double b=abc[1]-reduction, c=abc[2]-reduction;
            for (;; ++last) {
                if (last > limit)
                    throw std::length_error("Rotor population exceeds the J limit. Lower the temperature or use harmonic sticks.");
                const double j = last + 1.;
                const double g = 2.*j + 1., r = (g+2.) / g;
                const double ratio = (linear ? r : r*r) * std::exp(-(c*(2.*j+1.) + b)/kT);
                const double lowerBound = (j-firstJ)*(c*(j+firstJ) + b);
                const double logFirst = std::log(linear ? g : g*g) - lowerBound/kT;
                if (ratio < 1. && logFirst-minLogPopulation < std::log(1.e-10 * (1.-ratio))) break;
            }
        }
        if (!kT) last=firstJ;
        else if (linear && !(last%2 ? oddSpinWeight : evenSpinWeight)) --last;
        checkRange(abc,lowerD,0.,last);
        if (!linear) for (const auto& band:bands) checkRange(band.abc,band.distortion,0.,last+1);

        std::vector<RotationalLine> lines;
        double partition = 0.;
        // Quantize along the C2 exchange axis or the unique symmetry axis.
        // Apply the same right-handed permutation in every vibrational state.
        const int axis=pair ? m.exchangeAxis : (axial && m.rotor==Rotor::Oblate ? 2 : 0);
        auto permute=[&](const Vector3d& v) {
            const Vector3d ordered(v[axis],v[(axis+1)%3],v[(axis+2)%3]);
            if (axial && std::abs(ordered[1]-ordered[2])>2.e-7*ordered[1])
                throw std::invalid_argument("Axial Coriolis coupling requires equal transverse constants in each state.");
            return ordered;
        };
        const Vector3d constants=permute(abc);
        for (auto& b:bands) b.abc=permute(b.abc);
        Eigen::Matrix3d axes = m.axes;
        for (int i=0; i<3; ++i) axes.col(i)=m.axes.col((i+axis)%3);
        MatrixXd body = axes.transpose() * m.dipoleDerivatives;
        if (linear) {
            // Infer vibrational symmetry from displacements, independently of
            // the dipole Jacobian. A noisy transverse derivative of a stretch
            // must never create a perpendicular band or a forbidden Q branch.
            if (m.modes.cols() != body.cols() || !m.modes.rows() || m.modes.rows()%3 || !m.modes.allFinite())
                throw std::invalid_argument("Linear rotor bands require mass-weighted Cartesian modes.");
            for (Eigen::Index k = 0; k < body.cols(); ++k) {
                const Eigen::Map<const MatrixXd> mode(m.modes.col(k).data(),3,m.modes.rows()/3);
                const MatrixXd components = m.axes.transpose()*mode;
                const bool stretch=mode.cols()==2 || components.bottomRows(2).squaredNorm()<1.e-10;
                const bool bend=!stretch && components.row(0).squaredNorm()<1.e-10;
                if (stretch) body.col(k).tail<2>().setZero();
                if (bend) body(0,k) = 0.;
                // Only perpendicular bands have l=1 and a doubling term.
                // Mixed displacements require both upper expansions.
                const auto& b=bands[k];
                if (!bend) checkRange(b.abc,b.distortion,0.,last+1);
                if (!stretch) checkRange(b.abc,b.distortion,b.doubling,last+1,1);
            }
        }
        RotorBlock before, current, next;
        double origin = 0.;
        if (!linear) {
            current = rotorBlock(constants,0,axial);
            if (firstJ) {
                before = std::move(current);
                current = rotorBlock(constants,1,axial);
                for (int i = 0; i < current.energies.size(); ++i)
                    if (current.parity[i] < 0) { origin = current.energies[i]; break; }
            }
        }
        for (int J = firstJ; J <= last; ++J) {
            checkCancel(cancel);
            const double jj = J*(J+1.);
            if (!linear) next = rotorBlock(constants,J+1,axial);
            const auto population = [&](double energy, int parity) {
                const double spin = parity < 0 ? oddSpinWeight : evenSpinWeight;
                if (!spin) return 0.;
                // At zero temperature only the lowest allowed sublevel contributes.
                // Its common spin weight cancels even if it is extremely small.
                if (!kT) return energy == 0. ? 2.*J+1. : 0.;
                const double logSpin=parity<0 ? logOdd : logEven;
                return (2.*J+1.) * std::exp(logSpin-reference-energy/kT);
            };
            const double shift=lowerD*(jj-minJJ)*(jj+minJJ);
            const double p = linear ? population(abc[1]*(jj-minJJ)-shift,J%2 ? -1 : 1) : 0.;
            VectorXd populations;
            if (linear) partition += p;
            else {
                populations.resize(current.energies.size());
                for (int a = 0; a < populations.size(); ++a)
                    populations[a] = population(current.energies[a]-origin-shift,current.parity[a]);
                partition += populations.sum();
            }
            // A top has at most sum_{J=0..96} 3(2J+1)^2 = 3,650,595
            // candidate lines per mode. Using the partial partition sum
            // (a lower bound on the final sum) limits the additional omitted
            // area to <4e-12 of *each* retained fundamental, even a weak one.
            const double populationFloor=automaticTop ? negligible*partition : 0.;
            std::array<std::optional<RotorBlock>,3> commonUpper;
            for (int mode = 0; mode < m.frequenciesCm.size(); ++mode) {
                const double nu = m.frequenciesCm[mode];
                if (nu <= 0. || m.intensities[mode] <= bandFloor) continue;
                checkCancel(cancel);
                const Vector3d mu = body.col(mode);
                const auto& band=bands[mode];
                const double lineFloor=populationFloor*m.intensities[mode];
                for (int d = -1; d <= 1; ++d) {
                    const int upperJ = J+d;
                    if (upperJ < 0 || (!J && !upperJ)) continue;
                    const double xx=upperJ*(upperJ+1.);
                    if (linear) {
                        for (int l = 0; l <= 1; ++l) {
                            // Parallel Sigma-Sigma and perpendicular Pi-Sigma.
                            const double intensity = l ? mu.tail<2>().squaredNorm() : mu[0]*mu[0];
                            const double c = coupling(J,0,l,d);
                            // From a Sigma+ lower state P/R reach only e and
                            // Q only f. The split components share no branch.
                            const int parity=l ? (d ? 1 : -1) : 0;
                            const double u=xx-l*l;
                            const double nuLine=nu+abc[1]*(u-jj)+(band.abc[1]-abc[1])*u
                                +lowerD*jj*jj-band.distortion*u*u-.5*parity*band.doubling*xx;
                            if (!std::isfinite(nuLine)) throw std::runtime_error("Nonfinite linear rotational line.");
                            if (nuLine > 0. && p*intensity*c*c > 0.)
                                lines.push_back({mode,J,upperJ,0,l,nuLine,p*intensity*c*c,J%2 ? -1 : 1,parity});
                        }
                    } else {
                        // Changes in A,B,C affect both top energies and the
                        // K-mixing matrices used for transition strengths.
                        std::optional<RotorBlock> overrideBlock;
                        const auto& upper=[&]() -> const RotorBlock& {
                            if (band.abc==constants) return d<0 ? before : (d ? next : current);
                            auto& block=model.bands.count(mode) ? overrideBlock : commonUpper[d+1];
                            if (!block) block=rotorBlock(band.abc,upperJ,axial);
                            return *block;
                        }();
                        const auto strengths=axial ? MatrixXd{} : topStrengths(current,upper,J,d,mu);
                        for (int a = 0; a < current.energies.size(); ++a) {
                            const double prob = populations[a];
                            if (prob<=populationFloor) continue;
                            for (int b = 0; b < upper.energies.size(); ++b) {
                                double nuLine=nu+upper.energies[b]-current.energies[a]
                                    +lowerD*jj*jj-band.distortion*xx*xx;
                                double strength;
                                int k=0, kp=0;
                                if (axial) {
                                    k=current.projections[a];
                                    kp=upper.projections[b];
                                    const int l=kp-k;
                                    if (std::abs(l)>1) continue;
                                    const double c=coupling(J,k,l,d);
                                    strength=c*c*(l ? .5*mu.tail<2>().squaredNorm() : mu[0]*mu[0]);
                                    nuLine-=2.*band.abc[0]*band.zeta*kp*l;
                                } else strength=strengths(b,a);
                                if (!std::isfinite(nuLine)) throw std::runtime_error("Nonfinite rotational line.");
                                if (nuLine > 0. && strength > 1.e-24*m.intensities[mode] &&
                                    (!automaticTop || prob*strength>lineFloor))
                                    lines.push_back({mode,J,upperJ,a,b,nuLine,prob*strength,
                                        pair ? current.parity[a] : 0,0,k,kp});
                            }
                        }
                    }
                }
            }
            before = std::move(current);
            current = std::move(next);
        }
        if (!(partition > 0. && std::isfinite(partition))) throw std::runtime_error("Invalid rotor partition sum.");
        for (auto& line : lines) line.weight = (line.weight / partition) * intensityScale;
        return lines;
    }

    std::vector<Spectral::WeightedLine> InfraredLines(const NormalModes& m, double temperatureK,
        const std::atomic_bool* cancel, IRIntensityUnit unit, const RotorModel& model)
    {
        checkCancel(cancel);
        std::vector<Spectral::WeightedLine> lines;
        if (temperatureK < 0.) {
            const double intensityScale = checkedIRScale(m,temperatureK,unit);
            for (int k = 0; k < m.frequenciesCm.size(); ++k)
                if (m.frequenciesCm[k] > 0.)
                    lines.push_back({m.frequenciesCm[k] / wavenumberPerHartree,m.intensities[k] * intensityScale});
        } else {
            for (const auto& line : RotationalBands(m,temperatureK,cancel,1.,1.,unit,model))
                lines.push_back({line.wavenumberCm / wavenumberPerHartree,line.weight});
        }
        return lines;
    }
}
