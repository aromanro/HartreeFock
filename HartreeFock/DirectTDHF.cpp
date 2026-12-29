#include "DirectTDHF.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "UnrestrictedConfigurationInteractionSingles.h"
#include "TDHFDavidson.h"

#include <Eigen/Cholesky>
#include <Eigen/Householder>
#include <algorithm>
#include <limits>

namespace Spectral {
    namespace {
        using Matrix = Eigen::MatrixXd;
        using Index = Eigen::Index;
        using Complex = std::complex<double>;
        using InPlaceLLT = Eigen::LLT<Eigen::Ref<Matrix>>;

        void checkCancel(const std::atomic_bool* cancel)
        {
            if (cancel && *cancel) throw std::runtime_error("Polarizability calculation canceled.");
        }

        // Same lower bounds on A-B and on squared frequencies as in
        // solveSymmetricTDHF, tested without computing eigenvectors.
        bool stable(Matrix matrix, double threshold = 1.e-12)
        {
            matrix.diagonal().array() -= threshold;
            return InPlaceLLT(matrix).info() == Eigen::Success;
        }

        // Sturm count for a symmetric tridiagonal matrix with zero diagonal.
        Index countBelow(const Eigen::VectorXd& off, Index first, Index last, double value)
        {
            Index negatives=0;
            double pivot=0.;
            for (Index i=first; i<=last; ++i) {
                const double correction = i==first ? 0. : off[i-1]*(off[i-1]/pivot);
                pivot = -value-correction;
                if (std::abs(pivot)<(std::numeric_limits<double>::min)())
                    pivot=-(std::numeric_limits<double>::min)();
                if (pivot<0.) ++negatives;
            }
            return negatives;
        }

    }

    DirectTDHF::DirectTDHF(HartreeFock::HartreeFockAlgorithm& hf)
    {
        checkCancel(&hf.terminate);
        ElectronicSpectrum::captureReference(hf);
        Matrix A, B, dipole;
        if (const auto* rhf = dynamic_cast<const HartreeFock::RestrictedHartreeFock*>(&hf)) {
            HartreeFock::RestrictedConfigurationIInteractionSingles cis(rhf);
            if (!cis.Init()) throw std::runtime_error("RHF TDHF setup failed.");
            A = cis.getSpinAdaptedCISSinglet();
            B = cis.getSpinAdaptedSingletB();
            dipole = std::sqrt(2.) * cis.getOccupiedVirtualPositionMatrix();
        } else {
            const auto& uhf = dynamic_cast<const HartreeFock::UnrestrictedHartreeFock&>(hf);
            HartreeFock::UnrestrictedConfigurationInteractionSingles cis(uhf);
            auto blocks = cis.getUTDHFBlocks();
            A = std::move(blocks.A);
            B = std::move(blocks.B);
            dipole = cis.getOccupiedVirtualPositionMatrix();
            // Only a near-null A needs the more expensive UHF projection.
            if (A.rows() && !stable(A, HartreeFock::TDHF::darkEnergyTolerance))
                cis.removeDarkZeroModes(A, B, dipole);
        }
        reduce(std::move(A), std::move(B), dipole, &hf.terminate);
    }

    DirectTDHF::DirectTDHF(Matrix A, Matrix B, Matrix dipole)
    {
        reduce(std::move(A), std::move(B), dipole, nullptr);
    }

    void DirectTDHF::reduce(Matrix A, Matrix B, const Matrix& dipole, const std::atomic_bool* cancel)
    {
        checkCancel(cancel);
        if (A.rows() != A.cols() || B.rows() != A.rows() || B.cols() != A.cols() ||
            dipole.rows() != A.rows() || dipole.cols() != 3)
            throw std::invalid_argument("Invalid TDHF response dimensions.");
        if (!A.rows()) return;
        if (!A.allFinite() || !B.allFinite() || !dipole.allFinite() ||
            !A.isApprox(A.transpose()) || !B.isApprox(B.transpose()))
            throw std::invalid_argument("TDHF requires finite symmetric blocks and finite dipoles.");

        // A-B = L L^T, A+B = R R^T. Set S=R^T L, G=L^T D and Q=R^-1 D.
        // Solve [-zI, S^T; S, -zI] [x;y] = [0;Q], then alpha = 2 G^T x.
        // This is equivalent to (S^T S - z^2 I)x = G. Avoid forming S^T S:
        // squaring the energy range loses accuracy for diffuse / tight bases.
        const Index n=A.rows();
        Matrix minus = A - B;
        A += B;
        if (!minus.allFinite() || !A.allFinite() || !stable(minus))
            throw std::runtime_error("TDHF A - B is unstable or nearly singular.");
        checkCancel(cancel);
        Matrix G,Q;
        {
            InPlaceLLT L(minus), R(A);
            if (L.info()!=Eigen::Success || R.info()!=Eigen::Success)
                throw std::runtime_error("TDHF reference is unstable. Check A+B and A-B.");
            G = L.matrixU()*dipole;
            Q = R.matrixL().solve(dipole);
            minus.triangularView<Eigen::StrictlyUpper>().setZero();
            B.noalias() = R.matrixU()*minus;
        }
        minus.resize(0,0);
        A.resize(0,0);

        // Bidiagonalize S by successive left and right reflectors. Rotate
        // only the three source vectors, then interleave x and y so the
        // diagonal and superdiagonal of S become one tridiagonal off-band.
        off.resize(2*n-1);
        moments=Matrix::Zero(2*n,3);
        projection=Matrix::Zero(2*n,3);
        Eigen::VectorXd scratch((std::max)(n,Index(3)));
        for (Index i=0; i<n; ++i) {
            checkCancel(cancel);
            const Index k=n-i-1;
            double tau;
            auto column=B.col(i).tail(k+1);
            column.makeHouseholderInPlace(tau,off[2*i]);
            Q.bottomRows(k+1).applyHouseholderOnTheLeft(column.tail(k),tau,scratch.data());
            if (k) {
                B.bottomRightCorner(k+1,k).applyHouseholderOnTheLeft(column.tail(k),tau,scratch.data());
                auto row=B.row(i).tail(k);
                row.makeHouseholderInPlace(tau,off[2*i+1]);
                B.bottomRightCorner(k,k).applyHouseholderOnTheRight(row.tail(k-1).transpose(),tau,scratch.data());
                G.bottomRows(k).applyHouseholderOnTheLeft(row.tail(k-1).transpose(),tau,scratch.data());
            }
            projection.row(2*i)=G.row(i);
            moments.row(2*i+1)=Q.row(i);
        }
        checkCancel(cancel);
        if (!off.allFinite() || !moments.allFinite() || !projection.allFinite())
            throw std::runtime_error("Nonfinite TDHF response reduction.");
        // The eigenvalues occur in opposite pairs. A stable spectrum has
        // exactly n below the minimum positive frequency of 1e-6 hartree.
        if (countBelow(off,0,2*n-1,1.e-6)!=n)
            throw std::runtime_error("Check TDHF A + B stability or near-zero frequencies.");
    }

    DipoleResponse DirectTDHF::evaluate(double energy, double damping, const std::atomic_bool* cancel) const
    {
        DipoleResponse result(energy,damping);
        checkCancel(cancel);
        const Index n = moments.rows();
        if (!n) return result;
        const Complex shift(energy,damping);
        const double scale = (std::max)(std::abs(shift),off.cwiseAbs().maxCoeff());
        if (!std::isfinite(scale)) throw std::overflow_error("TDHF frequency is out of range.");
        Eigen::VectorXcd d = Eigen::VectorXcd::Constant(n,-shift);
        Eigen::VectorXcd upper = off.cast<Complex>(), second(n);
        Eigen::Matrix<Complex,Eigen::Dynamic,3> x = moments.cast<Complex>();

        // Complex Givens QR keeps two superdiagonals. Unlike elimination
        // without pivoting, it tolerates zero interior diagonal elements.
        for (Index i = 0; i+1 < n; ++i) {
            if (i % 256 == 0) checkCancel(cancel);
            const double r = std::hypot(std::abs(d[i]),off[i]);
            if (r == 0.) {
                second[i] = 0.;
                continue;
            }
            const Complex c = d[i]/r, u = upper[i];
            const double s = off[i]/r;
            d[i] = r;
            upper[i] = std::conj(c)*u + s*d[i+1];
            d[i+1] = c*d[i+1] - s*u;
            if (i+2 < n) {
                second[i] = s*upper[i+1];
                upper[i+1] *= c;
            }
            const Eigen::RowVector3cd next = x.row(i+1);
            x.row(i+1) = c*next - s*x.row(i);
            x.row(i) = std::conj(c)*x.row(i) + s*next;
        }

        // A Sturm count locates a singular block even when the last QR
        // diagonal is too large to detect the pole by itself. A singularity
        // is removable if the field does not drive that particular mode.
        const double tol = damping == 0. && energy != 0. ? 64.*std::numeric_limits<double>::epsilon() : 0.;
        Index first=0, last=n-1;
        for (Index i = n; i-- > 0;) {
            if (i % 256 == 0) checkCancel(cancel);
            if (i+1 < n) x.row(i) -= upper[i]*x.row(i+1);
            if (i+2 < n) x.row(i) -= second[i]*x.row(i+2);
            bool singular = std::abs(d[i]) <= tol*energy;
            if (tol && (i==n-1 || off[i]==0.)) {
                last=first=i;
                while (first>0 && off[first-1]!=0.) --first;
                const double delta=.5*tol*energy;
                singular = singular || countBelow(off,first,last,energy-delta)!=countBelow(off,first,last,energy+delta);
            }
            if (singular) {
                // In an irreducible block the last transformed equation
                // tests compatibility. Scale each field separately so a
                // strong transition along x cannot mask a weak y pole.
                for (int j=0; j<3; ++j) {
                    const double source=moments.col(j).segment(first,last-first+1).cwiseAbs().maxCoeff();
                    if (std::abs(x(i,j)) > tol*source)
                        throw std::domain_error("Undamped polarizability at a resonance. Choose another energy or add damping.");
                }
                x.row(i).setZero();
            } else x.row(i) /= d[i];
        }
        const double source = moments.cwiseAbs().maxCoeff();
        const double bound = 1.e-10 * (source + scale*x.cwiseAbs().maxCoeff());
        for (Index i = 0; i < n; ++i) {
            Eigen::RowVector3cd error = -shift*x.row(i) - moments.row(i).cast<Complex>();
            if (i) error += off[i-1]*x.row(i-1);
            if (i+1 < n) error += off[i]*x.row(i+1);
            if (!error.allFinite() || error.cwiseAbs().maxCoeff() > bound)
                throw std::runtime_error("Inaccurate TDHF response. Try a larger damping.");
        }
        const Eigen::Matrix3cd half = projection.transpose().cast<Complex>() * x;
        result.alpha = half + half.transpose();
        if (!result.alpha.allFinite()) throw std::overflow_error("Nonfinite polarizability.");
        checkCancel(cancel);
        return result;
    }
}
