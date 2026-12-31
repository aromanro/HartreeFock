#include "DipoleCoupling.h"
#include "HermanWallis.h"
#include "CoupledRotation.h"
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
        // A symmetric top has no preferred directions in its transverse
        // inertia plane. Pin one to a nucleus so the Wang functions rotate
        // with the molecule, including for perpendicular transition dipoles.
        void orientTop(NormalModes& m,const MatrixXd& centered)
        {
            const int z=detail::topAxis(m), x=(z+1)%3, y=(z+2)%3;
            const Vector3d axis=m.axes.col(z);
            const MatrixXd radial=centered-axis*(axis.transpose()*centered);
            const double radius=radial.colwise().norm().maxCoeff();
            for (int i=0;i<radial.cols();++i) if (radial.col(i).norm()>.5*radius) {
                m.axes.col(x)=radial.col(i).normalized();
                m.axes.col(y)=axis.cross(m.axes.col(x));
                break;
            }
        }

        // Choose a reproducible basis of each degenerate harmonic subspace
        // using the projections of body-fixed atomic displacements.
        void orientModes(NormalModes& m)
        {
            const int n=int(m.modes.cols());
            for (int first=0,end;first<n;first=end) {
                end=first+1;
                while (end<n && m.frequenciesCm[end]-m.frequenciesCm[first]<1.e-8) ++end;
                if (end-first<2 || m.frequenciesCm[first]<=0.) continue;
                auto modes=m.modes.middleCols(first,end-first);
                MatrixXd body(modes.rows(),modes.cols());
                for (int a=0;a<modes.rows();a+=3)
                    body.middleRows(a,3)=m.axes.transpose()*modes.middleRows(a,3);
                modes=(modes*detail::columnFrame(body)).eval();
            }
        }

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
        if (result.rotor==Rotor::Prolate || result.rotor==Rotor::Oblate) {
            orientTop(result,positions);
            orientModes(result);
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

        struct RotorBlock {
            VectorXd energies;
            MatrixXd vectors;
            Eigen::VectorXi parity;
            Eigen::VectorXi projections; // signed K in the axial model
        };

        RotorBlock rotorBlock(const Vector3d& abc, int J, int axis, bool axial=false)
        {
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
            // Simultaneously resolve K parity and reflection K <-> -K.
            // Diagonalizing only by parity lets roundoff mix an unresolved
            // doublet, changing its collision rates and optical phases.
            const int size=2*J+1;
            RotorBlock result{VectorXd(size),MatrixXd::Zero(size,size),Eigen::VectorXi(size),{}};
            const double transverse=.5*(abc[1]+abc[2]),delta=.25*(abc[1]-abc[2]);
            for (int first=0;first<4 && first<size;++first) {
                // In spectroscopic order i=J+Ka-Kc each of the four Wang
                // sectors recurs every four labels. C2 about z gives K
                // parity, C2 about x gives (-1)^J times reflection.
                const int ka=(first+1)/2,kc=J-first/2;
                const int powers[]={ka,ka+kc,kc}; // a, b, c
                const int odd=powers[axis]%2;
                const int sign=(J+powers[(axis+1)%3])%2 ? -1 : 1;
                const int start=odd ? 1 : sign>0 ? 0 : 2;
                const int n=1+(J-start)/2;
                VectorXd diagonal(n),offDiagonal(n-1);
                for (int i=0;i<n;++i) {
                    const int k=start+2*i;
                    diagonal[i]=abc[0]*k*k+transverse*(jj-k*k);
                    // The -1 to +1 element folds onto the diagonal.
                    if (k==1) diagonal[i]+=sign*delta*jj;
                    if (i+1<n) {
                        offDiagonal[i]=delta*std::sqrt((jj-k*(k+1.))*(jj-(k+1.)*(k+2.)));
                        if (!k) offDiagonal[i]*=std::sqrt(2.);
                    }
                }
                // Scale before Eigen's tridiagonal iteration. Normalization
                // is skipped by this entry point of the eigensolver.
                const double scale=J ? diagonal.maxCoeff() : 1.;
                Eigen::SelfAdjointEigenSolver<MatrixXd> eig;
                eig.computeFromTridiagonal(diagonal/scale,offDiagonal/scale);
                if (eig.info()!=Eigen::Success) throw std::runtime_error("Rotor diagonalization failed.");
                for (int i=0;i<n;++i) {
                    const int label=first+4*i;
                    result.energies[label]=scale*eig.eigenvalues()[i];
                    result.parity[label]=odd ? -1 : 1;
                    for (int t=0;t<n;++t) {
                        const int k=start+2*t;
                        const double v=eig.eigenvectors()(t,i)*(k ? std::sqrt(.5) : 1.);
                        result.vectors(J+k,label)=v;
                        if (k) result.vectors(J-k,label)=sign*v;
                    }
                }
            }
            return result;
        }

        // Transform the three body dipole components between the two
        // K-mixed rotor bases. The c component is purely imaginary.
        std::pair<MatrixXd,MatrixXd> topAmplitudes(const RotorBlock& lower, const RotorBlock& upper,
                                                  int J, int d, const Vector3d& mu)
        {
            MatrixXd re = MatrixXd::Zero(upper.energies.size(),lower.energies.size());
            MatrixXd im = re;
            for (int k = -J; k <= J; ++k) {
                for (int q = -1; q <= 1; ++q) {
                    const double c = detail::dipoleCoupling(J,k,q,d);
                    if (c == 0.) continue;
                    const int row = J+d+k+q, col = J+k;
                    if (!q) re(row,col) = mu[0]*c;
                    else {
                        re(row,col) = -q*mu[1]*c/std::sqrt(2.);
                        im(row,col) = -mu[2]*c/std::sqrt(2.);
                    }
                }
            }
            return {upper.vectors.transpose() * re * lower.vectors,upper.vectors.transpose() * im * lower.vectors};
        }

        // <j m, 2 q | j+d m+q>. Cancel the large factorials in the
        // Clebsch-Gordan sum before evaluating it. Only products with
        // at most five factors and at most three terms remain.
        double quadrupoleCoupling(int j,int m,int q,int d)
        {
            const int u=j+d, v=m+q;
            if (j+u<2 || std::abs(v)>u || (!q && !m && std::abs(d)==1)) return 0.;
            constexpr double factorial[]={1.,1.,2.,6.,24.};
            const auto falling=[](int start,int count) {
                double f=1.;
                for (int i=0;i<count;++i) f*=start-i;
                return f;
            };
            const double scale=(2.*u+1)*factorial[2+d]*factorial[2-d]*
                factorial[2+q]*factorial[2-q]/falling(j+u+3,5);
            double sum=0.;
            const int last=(std::min)({2-d,j-m,2+q});
            for (int z=(std::max)({0,q-d,2-d-j-m});z<=last;++z) {
                const int a=2-d-z, b=2+q-z, c=d-q+z;
                const double product=falling(j-m,z)*falling(u-v,c)*falling(j+m,a)*falling(u+v,b);
                sum+=(z%2 ? -1. : 1.)*std::sqrt(product)/
                    (factorial[z]*factorial[a]*factorial[b]*factorial[c]);
            }
            return std::sqrt(scale)*sum;
        }

        using Complex=std::complex<double>;
        using TensorComponents=std::array<Complex,5>;
        TensorComponents quadrupoleComponents(const Eigen::Matrix3d& q)
        {
            // In the cyclically permuted frame z,x,y, use the same
            // Condon-Shortley phases as for the dipole above.
            const Complex one=-std::sqrt(2./3.)*Complex(q(0,1),q(0,2));
            const Complex two=Complex(q(1,1)-q(2,2),2.*q(1,2))/std::sqrt(6.);
            return {std::conj(two),-std::conj(one),q(0,0),one,two};
        }

        std::pair<MatrixXd,MatrixXd> quadrupoleAmplitudes(const RotorBlock& lower, const RotorBlock& upper,
                                                         int j,int d,const TensorComponents& t)
        {
            MatrixXd re=MatrixXd::Zero(upper.energies.size(),lower.energies.size()),im=re;
            for (int k=-j;k<=j;++k) for (int q=-2;q<=2;++q) {
                const double cg=quadrupoleCoupling(j,k,q,d);
                if (!cg) continue;
                const int row=j+d+k+q, col=j+k;
                re(row,col)=cg*t[q+2].real();
                im(row,col)=cg*t[q+2].imag();
            }
            return {upper.vectors.transpose()*re*lower.vectors,upper.vectors.transpose()*im*lower.vectors};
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

    double MultipoleRecoupling(int lowerJ,int upperJ,int step,int rank)
    {
        if (lowerJ<0 || upperJ<0 || lowerJ>100000 || upperJ>100000 ||
            std::abs(upperJ-lowerJ)>1 || (rank!=1 && rank!=2) || step<0 || step>rank)
            throw std::invalid_argument("Invalid optical J pair, multipole rank or transfer step.");
        const double j=(std::min)(lowerJ,upperJ), u=j+step;
        if (j+u<rank) return 0.;
        // Reduction of the magnetic sum in DipoleRecoupling for a
        // rank-r transfer. The Q branch gives the angular momentum
        // scalar product. For P and R the saturated triangle in the
        // 6-j symbol leaves a single term. No loop over M is needed.
        if (lowerJ==upperJ) {
            if (!j) return 0.;
            const double a=j*(j+1.),b=u*(u+1.);
            return (a+b-rank*(rank+1.))/(2.*std::sqrt(a*b));
        }
        const double s=j+u;
        const double numerator=(s-rank+1.)*(s-rank+2.)*(s+rank+2.)*(s+rank+3.);
        const double denominator=(2.*j+2.)*(2.*u+2.)*
            std::sqrt((2.*j+1.)*(2.*j+3.)*(2.*u+1.)*(2.*u+3.));
        return std::sqrt(numerator/denominator);
    }

    MatrixXd detail::RotorParents(const Vector3d& orderedConstants,int j,int axis)
    {
        return rotorBlock(orderedConstants,j,axis).vectors;
    }

    std::vector<MultipoleLevel> MultipoleLadder(const NormalModes& m,const Vector3d& dipolePrincipal,
        const Eigen::Matrix3d& quadrupolePrincipal,int rank,int maxJ,const std::atomic_bool* cancel,int linearL)
    {
        checkCancel(cancel);
        const bool linear=m.rotor==Rotor::Linear;
        if (m.rotor==Rotor::Atom || (rank!=1 && rank!=2) || maxJ<0 || maxJ>(linear ? 100000 : 99) ||
            linearL<0 || linearL>(linear ? (std::min)(32,maxJ) : 0) ||
            !(rank==1 ? dipolePrincipal.allFinite() : quadrupolePrincipal.allFinite()))
            throw std::invalid_argument("Invalid multipole rotor, moment, rank, projection or J cutoff.");
        validateRotor(m.rotationalCm,linear,0.);
        checkRange(m.rotationalCm,0.,0.,maxJ+rank);
        const bool pair=m.rotor==Rotor::Asymmetric && m.exchangeAxis>=0 && m.exchangeAxis<3;
        const int axis=detail::topAxis(m);
        // As in the harmonic rotor, the first axis defines K and the
        // next two are the transverse axes of a right-handed frame.
        Vector3d abc,mu=Vector3d::Zero();
        Eigen::Matrix3d q=Eigen::Matrix3d::Zero();
        for (int i=0;i<3;++i) {
            const int a=(axis+i)%3;
            abc[i]=m.rotationalCm[a];
            if (rank==1) mu[i]=dipolePrincipal[a];
            else for (int k=0;k<3;++k) q(i,k)=quadrupolePrincipal(a,(axis+k)%3);
        }
        if (rank==2) {
            q=(.5*q+.5*q.transpose()).eval();
            const double trace=q.trace();
            q.diagonal().array()-=trace/3.;
        }
        if (linear) {
            // A permanent linear tensor in its molecular frame has q=0
            // only. Project out transverse numerical noise.
            const double component=rank==1 ? mu[0] : q(0,0);
            const double sign=component>0. ? 1. : component<0. ? -1. : 0.;
            const double b=abc[1];
            std::vector<MultipoleLevel> levels(maxJ+1);
            for (int j=linearL;j<=maxJ;++j) {
                checkCancel(cancel);
                auto& state=levels[j];
                state={j,linearL,b*(j*(j+1.)-linearL*linearL),{},j%2 ? -1 : 1};
                if (!sign) continue;
                for (int d=-rank;d<=rank;++d) {
                    if (j+d<linearL) continue;
                    const double a=sign*(rank==1 ? detail::dipoleCoupling(j,linearL,0,d) : quadrupoleCoupling(j,linearL,0,d));
                    if (a) state.jumps.push_back({j+d,linearL,b*d*(2.*j+d+1.),a*a,a});
                }
            }
            return levels;
        }

        // The vector view gives the same Frobenius norm without Eigen 5.0's
        // fixed-size matrix innerVector assertion. Keep scaled accumulation
        // so very small or large multipoles still normalize correctly.
        const double norm=rank==1 ? mu.stableNorm() : std::sqrt(2./3.)*q.reshaped().stableNorm();
        if (!std::isfinite(norm)) throw std::invalid_argument("Nonfinite multipole norm.");
        if (norm>0.) {
            if (rank==1) mu/=norm;
            else q/=norm;
        }
        const auto tensor=quadrupoleComponents(q);
        std::vector<MultipoleLevel> levels((maxJ+1)*(maxJ+1));
        // A rolling window of adjacent J blocks gives the exact same
        // signed eigenvectors for forward and reverse transitions.
        std::array<RotorBlock,3> blocks;
        for (int k=0;k<rank;++k) blocks[k]=rotorBlock(abc,k,axis);
        for (int j=0;j<=maxJ;++j) {
            checkCancel(cancel);
            blocks[(j+rank)%3]=rotorBlock(abc,j+rank,axis);
            const auto& lower=blocks[j%3];
            for (int i=0;i<2*j+1;++i) {
                auto& level=levels[j*j+i];
                level.J=j;
                level.sublevel=i;
                level.energyCm=lower.energies[i];
                level.exchangeParity=pair ? lower.parity[i] : 0;
            }
            if (!norm) continue;
            for (int d=0;d<=rank;++d) {
                const int u=j+d;
                if (j+u<rank) continue;
                checkCancel(cancel);
                const auto& upper=blocks[u%3];
                const auto [re,im]=rank==1 ? topAmplitudes(lower,upper,j,d,mu)
                                           : quadrupoleAmplitudes(lower,upper,j,d,tensor);
                const double reverse=(d%2 ? -1. : 1.)*std::sqrt((2.*j+1.)/(2.*u+1.));
                for (int i=0;i<2*j+1;++i) {
                    auto& source=levels[j*j+i];
                    for (int k=d ? 0 : i;k<2*u+1;++k) {
                        const Complex a(re(k,i),im(k,i));
                        const double p=std::norm(a);
                        if (p<=1.e-24) continue; // numerical zeros, as in RotationalBands
                        const double delta=upper.energies[k]-source.energyCm;
                        source.jumps.push_back({u,k,delta,p,a});
                        if (u<=maxJ && (d || i!=k)) {
                            const Complex b=reverse*std::conj(a);
                            levels[u*u+k].jumps.push_back({j,source.sublevel,-delta,std::norm(b),b});
                        }
                    }
                }
            }
        }
        return levels;
    }

    double DipoleRecoupling(int lowerJ, int upperJ, int step)
    {
        if (lowerJ<0 || upperJ<0 || lowerJ>100000 || upperJ>100000 ||
            std::abs(upperJ-lowerJ)>1 || (step!=0 && step!=1))
            throw std::invalid_argument("Invalid optical J pair or dipole transfer step.");
        const int branch=upperJ-lowerJ, limit=(std::min)(lowerJ,upperJ);
        double sum=0.;
        for (int m=-limit;m<=limit;++m) {
            const double optical=detail::dipoleCoupling(lowerJ,m,0,branch);
            for (int p=-1;p<=1;++p) {
                if (std::abs(m+p)>limit+step) continue;
                sum+=optical*detail::dipoleCoupling(lowerJ+step,m+p,0,branch)
                    *detail::dipoleCoupling(lowerJ,m,p,step)*detail::dipoleCoupling(upperJ,m,p,step);
            }
        }
        // The squared norm of the q=0 optical tensor is g_upper / 3.
        // The fourth root converts both collision matrix elements from
        // one-way amplitudes to the geometric means of the two directions.
        const double l=2.*lowerJ+1., u=2.*upperJ+1.;
        const double ll=l+2.*step, uu=u+2.*step;
        const double value=sum*3./std::sqrt(u*uu)*std::pow((l*u)/(ll*uu),.25);
        if (!std::isfinite(value) || std::abs(value)>1.+1.e-10)
            throw std::runtime_error("Invalid dipole recoupling normalization.");
        return std::clamp(value,-1.,1.);
    }

    std::vector<RotorLevel> WaterDipoleLadder(const Vector3d& abc, int exchangeAxis, int maxJ,
                                              const std::atomic_bool* cancel)
    {
        checkCancel(cancel);
        validateRotor(abc,false,0.);
        if (maxJ<0 || maxJ>96 || exchangeAxis<0 || exchangeAxis>1 ||
            abc[0]==abc[1] || abc[1]==abc[2])
            throw std::invalid_argument("Use an asymmetric rotor, exchange axis a or b and maximum J from 0 to 96.");
        checkRange(abc,0.,0.,maxJ+1);
        // A common b,c,a frame is essential: a- and b-type optical
        // amplitudes and the permanent dipole must share level phases.
        const Vector3d constants(abc[1],abc[2],abc[0]);
        const Vector3d mu=Vector3d::Unit(exchangeAxis==1 ? 0 : 2);
        std::vector<RotorLevel> levels((maxJ+1)*(maxJ+1));
        auto current=rotorBlock(constants,0,1);
        for (int j=0;j<=maxJ;++j) {
            checkCancel(cancel);
            const int size=2*j+1;
            for (int i=0;i<size;++i) {
                auto& state=levels[j*j+i];
                state.J=j;
                state.Ka=(i+1)/2;
                state.Kc=j-i/2;
                state.exchangeParity=exchangeAxis==1 ? current.parity[i] : (state.Ka%2 ? -1 : 1);
                state.energyCm=current.energies[i];
            }
            auto next=rotorBlock(constants,j+1,1);
            // Each pair needs one transform. Recover the reverse amplitude
            // by detailed balance, with the Condon-Shortley phase for a
            // real b component and its conjugate for the imaginary a one.
            for (int d=j ? 0 : 1;d<=1;++d) {
                checkCancel(cancel);
                const auto& target=d ? next : current;
                const int u=j+d;
                const auto [re,im]=topAmplitudes(current,target,j,d,mu);
                const auto& amplitudes=exchangeAxis==1 ? re : im;
                const double reverse=(exchangeAxis==1 ? 1. : -1.)*(d ? -1. : 1.)
                                     *std::sqrt((2.*j+1.)/(2.*u+1.));
                for (int i=0;i<size;++i) {
                    auto& source=levels[j*j+i];
                    for (int k=d ? 0 : i+1;k<2*u+1;++k) {
                        const int ka=(k+1)/2, kc=u-k/2;
                        // The dipole preserves proton exchange. Delta Kc
                        // is odd, Delta Ka is even for a and odd for b.
                        if ((source.Kc+kc)%2==0 || (source.Ka+ka)%2!=exchangeAxis) continue;
                        const double a=amplitudes(k,i);
                        if (a*a==0.) continue;
                        const double gap=target.energies[k]-source.energyCm;
                        source.jumps.push_back({u,ka,kc,gap,a*a,a});
                        if (u<=maxJ) {
                            const double b=reverse*a;
                            levels[u*u+k].jumps.push_back({j,source.Ka,source.Kc,-gap,b*b,b});
                        }
                    }
                }
            }
            current=std::move(next);
        }
        return levels;
    }

    std::vector<RotationalLine> RotationalBands(const NormalModes& m, double temperatureK,
        const std::atomic_bool* cancel, double evenSpinWeight, double oddSpinWeight, IRIntensityUnit unit,
        const RotorModel& model, LinearPolarization polarization, RotationalWeight weighting)
    {
        checkCancel(cancel);
        const double intensityScale = checkedIRScale(m,temperatureK,unit);
        if (weighting!=RotationalWeight::Absorption && weighting!=RotationalWeight::Angular)
            throw std::invalid_argument("Unknown rotational intensity weighting.");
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
        const int axis=detail::topAxis(m);
        auto response=m.hermanWallis;
        if (!response.empty() && (response.size()!=bands.size() || weighting!=RotationalWeight::Absorption))
            throw std::invalid_argument("Herman-Wallis intensities need absorption weighting and one response per band.");
        std::vector<bool> active(bands.size());
        for (size_t i=0;i<response.size();++i) active[i]=detail::prepareResponse(response[i],axis);
        VectorXd referenceArea=VectorXd::Zero(m.intensities.size());
        const auto photon=[&](double nu) { return nu*(kT>0. ? -std::expm1(-nu/kT) : 1.); };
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
            const bool harmonic=polarization==LinearPolarization::Displacement;
            if (harmonic && (m.modes.cols()!=body.cols() || !m.modes.rows() || m.modes.rows()%3 || !m.modes.allFinite()))
                throw std::invalid_argument("Linear rotor bands require mass-weighted Cartesian modes.");
            for (Eigen::Index k = 0; k < body.cols(); ++k) {
                bool stretch,bend;
                if(harmonic) {
                    const Eigen::Map<const MatrixXd> mode(m.modes.col(k).data(),3,m.modes.rows()/3);
                    const MatrixXd components = m.axes.transpose()*mode;
                    stretch=mode.cols()==2 || components.bottomRows(2).squaredNorm()<1.e-10;
                    bend=!stretch && components.row(0).squaredNorm()<1.e-10;
                } else {
                    const double tolerance=1.e-14*body.col(k).squaredNorm();
                    stretch=m.massesU.size()==2 || body.col(k).tail<2>().squaredNorm()<=tolerance;
                    bend=!stretch && body(0,k)*body(0,k)<=tolerance;
                }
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
            current = rotorBlock(constants,0,axis,axial);
            if (firstJ) {
                before = std::move(current);
                current = rotorBlock(constants,1,axis,axial);
                for (int i = 0; i < current.energies.size(); ++i)
                    if (current.parity[i] < 0) { origin = current.energies[i]; break; }
            }
        }
        for (int J = firstJ; J <= last; ++J) {
            checkCancel(cancel);
            const double jj = J*(J+1.);
            if (!linear) next = rotorBlock(constants,J+1,axis,axial);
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
            // angular weight to <4e-12 of each retained fundamental before line factors.
            const double populationFloor=automaticTop ? negligible*partition : 0.;
            std::array<std::optional<RotorBlock>,3> commonUpper;
            for (int mode = 0; mode < m.frequenciesCm.size(); ++mode) {
                const double nu = m.frequenciesCm[mode];
                if (nu <= 0. || m.intensities[mode] <= bandFloor) continue;
                checkCancel(cancel);
                const Vector3d mu = body.col(mode);
                const double moment=mu.norm();
                if (!moment) continue;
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
                            const double c = detail::dipoleCoupling(J,0,l,d);
                            // From a Sigma+ lower state P/R reach only e and
                            // Q only f. The split components share no branch.
                            const int parity=l ? (d ? 1 : -1) : 0;
                            const double u=xx-l*l;
                            const double nuLine=nu+abc[1]*(u-jj)+(band.abc[1]-abc[1])*u
                                +lowerD*jj*jj-band.distortion*u*u-.5*parity*band.doubling*xx;
                            if (!std::isfinite(nuLine)) throw std::runtime_error("Nonfinite linear rotational line.");
                            if (nuLine > 0. && p*intensity*c*c > 0.) {
                                Complex amplitude=l ? Complex(-mu[1],-mu[2]) : Complex(mu[0],0.);
                                double corrected=intensity;
                                if (active[mode]) {
                                    referenceArea[mode]+=p*intensity*c*c*photon(nuLine);
                                    const auto& h=response[mode];
                                    const auto shift=[&](int a) {
                                        return .5*(u*(h.upper[a](1,1)+h.upper[a](2,2))
                                                 +jj*(h.lower[a](1,1)+h.lower[a](2,2)));
                                    };
                                    amplitude+=l ? Complex(-shift(1),-shift(2)) : Complex(shift(0),0.);
                                    corrected=std::norm(amplitude);
                                    if (!corrected) continue;
                                }
                                lines.push_back({mode,J,upperJ,0,l,nuLine,p*corrected*c*c,J%2 ? -1 : 1,
                                    parity,0,0,(amplitude/moment)*c});
                            }
                        }
                    } else {
                        // Changes in A,B,C affect both top energies and the
                        // K-mixing matrices used for transition strengths.
                        std::optional<RotorBlock> overrideBlock;
                        const auto& upper=[&]() -> const RotorBlock& {
                            if (band.abc==constants) return d<0 ? before : (d ? next : current);
                            auto& block=model.bands.count(mode) ? overrideBlock : commonUpper[d+1];
                            if (!block) block=rotorBlock(band.abc,upperJ,axis,axial);
                            return *block;
                        }();
                        const auto [re,im]=axial ? std::pair<MatrixXd,MatrixXd>{} : topAmplitudes(current,upper,J,d,mu);
                        Eigen::MatrixXcd correction;
                        if (active[mode]) {
                            correction=detail::topResponse(response[mode],J,d);
                            if (!axial) {
                                const MatrixXd real=upper.vectors.transpose()*correction.real()*current.vectors;
                                const MatrixXd imag=upper.vectors.transpose()*correction.imag()*current.vectors;
                                correction.real()=real;
                                correction.imag()=imag;
                            }
                        }
                        for (int a = 0; a < current.energies.size(); ++a) {
                            const double prob = populations[a];
                            if (prob<=populationFloor) continue;
                            for (int b = 0; b < upper.energies.size(); ++b) {
                                double nuLine=nu+upper.energies[b]-current.energies[a]
                                    +lowerD*jj*jj-band.distortion*xx*xx;
                                double strength;
                                Complex amplitude;
                                int k=0, kp=0;
                                if (axial) {
                                    k=current.projections[a];
                                    kp=upper.projections[b];
                                    const int l=kp-k;
                                    if (std::abs(l)>1) continue;
                                    const double c=detail::dipoleCoupling(J,k,l,d);
                                    strength=c*c*(l ? .5*mu.tail<2>().squaredNorm() : mu[0]*mu[0]);
                                    amplitude=l ? Complex(-l*mu[1],-mu[2])*(c/std::sqrt(2.)) : Complex(c*mu[0],0.);
                                    nuLine-=2.*band.abc[0]*band.zeta*kp*l;
                                } else {
                                    amplitude={re(b,a),im(b,a)};
                                    strength=re(b,a)*re(b,a)+im(b,a)*im(b,a);
                                }
                                if (!std::isfinite(nuLine)) throw std::runtime_error("Nonfinite rotational line.");
                                if (active[mode] && nuLine>0.) {
                                    if (strength>1.e-24*m.intensities[mode] && (!automaticTop || prob*strength>lineFloor))
                                        referenceArea[mode]+=prob*strength*photon(nuLine);
                                    amplitude+=axial ? correction(upperJ+kp,J+k) : correction(b,a);
                                    strength=std::norm(amplitude);
                                    if (!std::isfinite(strength)) throw std::runtime_error("Nonfinite rotor intensity.");
                                }
                                if (nuLine > 0. && strength > 1.e-24*m.intensities[mode] &&
                                    (!automaticTop || prob*strength>lineFloor))
                                    lines.push_back({mode,J,upperJ,a,b,nuLine,prob*strength,
                                        pair ? current.parity[a] : 0,0,k,kp,amplitude/moment});
                            }
                        }
                    }
                }
            }
            before = std::move(current);
            current = std::move(next);
        }
        if (!(partition > 0. && std::isfinite(partition))) throw std::runtime_error("Invalid rotor partition sum.");
        if (weighting==RotationalWeight::Angular) {
            for (auto& line : lines) line.weight = (line.weight / partition) * intensityScale;
            return lines;
        }

        // Normalize frequency weighting on the unperturbed spectrum. A
        // change to the actual dipole can change the total band strength.
        for (auto& line : lines) {
            line.weight*=photon(line.wavenumberCm);
            if (!active[line.mode]) referenceArea[line.mode]+=line.weight;
        }
        checkCancel(cancel);
        for (auto& line : lines) {
            const double sum=referenceArea[line.mode];
            if (!(sum>0. && std::isfinite(sum)))
                throw std::runtime_error("Invalid rotational absorption strength.");
            line.weight=(line.weight/sum)*m.intensities[line.mode]*intensityScale;
            if (!std::isfinite(line.weight)) throw std::runtime_error("Nonfinite rotational absorption strength.");
        }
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
