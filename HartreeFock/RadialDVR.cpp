#include "RadialDVR.h"
#include "CI.h"
#include <Eigen/Eigenvalues>
#include <unsupported/Eigen/FFT>
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <vector>

namespace HartreeFock::DVR {
    using Eigen::VectorXd;
    namespace {
        // Orthonormal DST-I by a single complex convolution. For i,j=1..n,
        // exp(i*pi*ij/(n+1)) = phase[i]*phase[j]*conj(phase[i-j]).
        // Power-of-two padding avoids slow prime-length transforms even on
        // odd grids. Save the convolution kernel and buffers across products.
        class SineTransform {
            using Complex = std::complex<double>;
            Eigen::FFT<double> fft;
            std::vector<Complex> phase, kernel, work, spectrum;
            const int n;
            const double scale;
        public:
            explicit SineTransform(int size) : n(size), scale(std::sqrt(2./(n+1.))) {
                int length=1;
                while (length<2*n) length*=2;
                work.resize(length);
                spectrum.resize(length);
                kernel.resize(length);
                phase.resize(n+1);
                const double angle=std::acos(-1.)/(2.*(n+1.));
                for (int j=0;j<=n;++j)
                    phase[j]=std::polar(1.,angle*((j*j)%(4*(n+1))));
                work[0]=1.;
                for (int j=1;j<n;++j) work[j]=work[length-j]=std::conj(phase[j]);
                fft.fwd(kernel,work);
            }

            VectorXd operator()(const VectorXd& x) {
                for (int j=0;j<n;++j) work[j]=phase[j+1]*x[j];
                std::fill(work.begin()+n,work.end(),Complex{});
                fft.fwd(spectrum,work);
                for (std::size_t j=0;j<spectrum.size();++j) spectrum[j]*=kernel[j];
                fft.inv(work,spectrum);
                VectorXd y(n);
                for (int j=0;j<n;++j) y[j]=scale*std::imag(phase[j+1]*work[j]);
                return y;
            }
        };
    }

    bool symmetric(const VectorXd& potential)
    {
        // Compare the actual centrifugal-plus-electronic potential. Do not
        // force symmetry on a tilted well or a nonzero centrifugal field.
        const double scale = (std::min)(1., potential.cwiseAbs().maxCoeff());
        for (Eigen::Index i=0;i<potential.size()/2;++i) {
            const double a=potential[i], b=potential[potential.size()-1-i];
            if (std::abs(a-b)>64.*std::numeric_limits<double>::epsilon()*
                (std::max)({scale,std::abs(a),std::abs(b)})) return false;
        }
        return true;
    }

    void resolveParity(CI::Eigenstates& states,double maxKinetic)
    {
        // An arbitrary rotation of an unresolved doublet can localize the
        // ground state in either well. Diagonalize reflection inside the
        // pair. Bound states on a symmetric interval alternate even and odd.
        for (Eigen::Index i=0;i+1<states.energies.size();++i) {
            const double gap=states.energies[i+1]-states.energies[i];
            const double roundoff=128.*std::numeric_limits<double>::epsilon()*maxKinetic;
            if (gap>(std::max)(roundoff,1.e-6*std::abs(states.energies[i]))) continue;
            auto pair=states.vectors.middleCols<2>(i);
            const Eigen::Matrix2d reflection=pair.transpose()*pair.colwise().reverse();
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> parity(reflection);
            if (parity.info()!=Eigen::Success || parity.eigenvalues()[0]>-1.+1.e-8 ||
                parity.eigenvalues()[1]<1.-1.e-8) continue;
            Eigen::Matrix2d rotation=parity.eigenvectors();
            if (i%2==0) rotation.col(0).swap(rotation.col(1));
            pair=(pair*rotation).eval();
            ++i;
        }
    }

    CI::Eigenstates davidson(const VectorXd& potential,const VectorXd& kinetic,
        double step,double mass,int roots,VectorXd& tail,const std::atomic_bool* cancel,
        const Eigen::MatrixXd& guesses)
    {
        const int n=int(potential.size());
        const auto check=[&] {
            if (cancel && *cancel) throw std::runtime_error("Radial DVR calculation cancelled.");
        };
        check();
        SineTransform transform(n);
        auto action=[&](const VectorXd& x) {
            check();
            VectorXd y=transform(kinetic.cwiseProduct(transform(x)));
            y+=potential.cwiseProduct(x);
            return y;
        };
        // A diagonal preconditioner in position space barely changes across
        // a fine grid. Factor the positive three-point difference operator
        // once, using the same walls and shifted potential. This only filters
        // search vectors. The Ritz matrix and residuals use the sine kinetic.
        const double t=.5/(mass*step*step);
        VectorXd d=potential.array()+2.*t;
        for (int j=1;j<n;++j) d[j]-=t*(t/d[j-1]);
        if (!(d.minCoeff()>0.) || !d.allFinite())
            throw std::runtime_error("Invalid radial DVR preconditioner.");
        auto inverse=[&](VectorXd& v) {
            check();
            for (int i=1;i<n;++i) v[i]+=(t/d[i-1])*v[i-1];
            v[n-1]/=d[n-1];
            for (int i=n-2;i>=0;--i) v[i]=(v[i]+t*v[i+1])/d[i];
        };
        // Scale down both tolerances for small Hamiltonians. An absolute
        // floor in hartree can accept the initial guesses as eigenvectors.
        const double scale=(std::min)(1.,kinetic[n-1]);
        const double tolerance=(std::max)(2.e-13*scale,32.*std::numeric_limits<double>::epsilon()*kinetic[n-1]);
        const auto bytes=CIWorkspaceLimit({});
        // Account for the previous shell, its normalized seeds and the FFT
        // buffers separately from the solver's basis and projected problem.
        const auto reserved=2*std::size_t(guesses.size())*sizeof(double)+std::size_t(n)*512;
        if (reserved>=bytes) throw std::length_error("Radial DVR workspace exceeded.");
        const bool reflect=symmetric(potential);
        const int solved=roots+(reflect && roots<n);
        auto result=CI::davidson(action,potential,solved,tolerance,bytes-reserved,0,300,guesses,1.e-12*scale,inverse);
        if (reflect) resolveParity(result,kinetic[n-1]);
        if (solved>roots) {
            result.energies.conservativeResize(roots);
            result.vectors.conservativeResize(Eigen::NoChange,roots);
        }
        tail.resize(roots);
        for (int i=0;i<roots;++i) {
            check();
            tail[i]=transform(result.vectors.col(i)).tail((n+9)/10).squaredNorm();
        }
        return result;
    }
}
