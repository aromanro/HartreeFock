#include "HermanWallis.h"
#include "Constants.h"
#include "DipoleCoupling.h"
#include <cmath>
#include <stdexcept>

namespace HartreeFock {
using Eigen::Matrix3d;
using Eigen::MatrixXd;
using Eigen::Vector3d;
using Eigen::VectorXd;
using Spectral::wavenumberPerHartree;

std::vector<Matrix3d> detail::rotationGradients(const NormalModes& m,const VectorXd& x)
{
    const auto n=m.massesU.size();
    if (n<2 || !m.massesU.allFinite() || m.massesU.minCoeff()<=0. ||
        x.size()!=3*n || !x.allFinite() || m.modes.rows()!=3*n ||
        m.modes.cols()!=m.frequenciesCm.size() || !m.modes.allFinite() ||
        !m.axes.allFinite() || !(m.axes.transpose()*m.axes).isIdentity(1.e-7) ||
        !m.rotationalCm.allFinite() || m.rotationalCm.minCoeff()<0. ||
        m.rotationalCm[1]<=0. || m.rotationalCm[2]<=0. ||
        (m.rotor==Rotor::Linear)!=(m.rotationalCm[0]==0.))
        throw std::invalid_argument("Check geometry, isotope masses and normal modes for Herman-Wallis intensities.");
    const VectorXd mass=m.massesU*ElectronMassesPerU;
    MatrixXd r=Eigen::Map<const MatrixXd>(x.data(),3,n);
    const Vector3d center=r*mass/mass.sum();
    r.colwise()-=center;
    r=m.axes.transpose()*r*mass.cwiseSqrt().asDiagonal();
    const Matrix3d rr=r*r.transpose();
    const Matrix3d inertia=rr.trace()*Matrix3d::Identity()-rr;
    // AnalyzeVibrations averages nearly equal principal moments. Discard
    // the null axis for a linear molecule, including after isotope changes.
    const Vector3d inverse=2.*m.rotationalCm/wavenumberPerHartree;
    const Matrix3d active=Vector3d(m.rotor==Rotor::Linear ? 0. : 1.,1.,1.).asDiagonal();
    if (!(inverse.asDiagonal()*inertia).isApprox(active,5.e-4))
        throw std::invalid_argument("Geometry and rotational constants disagree for Herman-Wallis intensities.");
    std::vector<Matrix3d> result(m.modes.cols());
    for (int k=0;k<m.modes.cols();++k) {
        const MatrixXd u=m.axes.transpose()*Eigen::Map<const MatrixXd>(m.modes.col(k).data(),3,n);
        const Matrix3d a=r*u.transpose();
        const Matrix3d dI=2.*a.trace()*Matrix3d::Identity()-a-a.transpose();
        // Differentiate the inverse in the equilibrium Eckart frame.
        // Keeping off-diagonal terms is essential for asymmetric tops.
        result[k]=(-.5*wavenumberPerHartree)*(inverse.asDiagonal()*dI*inverse.asDiagonal());
    }
    return result;
}

std::vector<HermanWallis> HarmonicHermanWallis(const NormalModes& m,const VectorXd& x,
    const Vector3d& permanentDipole)
{
    if (!permanentDipole.allFinite() || !m.frequenciesCm.allFinite() ||
        (m.frequenciesCm.array()<=0.).any())
        throw std::invalid_argument("Expected a finite permanent dipole and positive harmonic frequencies.");
    const auto g=detail::rotationGradients(m,x);
    const Vector3d mu=m.axes.transpose()*permanentDipole;
    std::vector<HermanWallis> result(g.size());
    // <1|Q|0> cancels the identical harmonic factor on the bare dipole.
    // Admixture of |0> into |1> and of |1> into |0> have opposite signs.
    for (size_t k=0;k<g.size();++k) for (int a=0;a<3;++a) {
        result[k].upper[a]=(mu[a]/m.frequenciesCm[k])*g[k];
        result[k].lower[a]=-result[k].upper[a];
    }
    return result;
}

bool detail::prepareResponse(HermanWallis& h,int axis)
{
    bool active=false;
    for (auto* tensor:{&h.upper,&h.lower}) {
        const auto initial=*tensor;
        for (int a=0;a<3;++a) {
            const auto& g=initial[(a+axis)%3];
            if (!g.allFinite() || !g.isApprox(g.transpose(),1.e-10))
                throw std::invalid_argument("Expected symmetric finite Herman-Wallis response tensors.");
            active|=!g.isZero(0.);
            if (axis) for (int i=0;i<3;++i) for (int j=0;j<3;++j)
                (*tensor)[a](i,j)=g((i+axis)%3,(j+axis)%3);
        }
    }
    return active;
}

namespace {
    using Complex=std::complex<double>;
    // <j,k+d|J.G.J|j,k> in body-fixed (z,x,y) order. Body J_y has
    // the opposite ladder sign to space J_y. Only five diagonals survive.
    Complex quadratic(const Matrix3d& g,int j,int k,int d)
    {
        const double jj=j*(j+1.);
        if (!d) return g(0,0)*k*k+.5*(g(1,1)+g(2,2))*(jj-k*k);
        const int sign=d>0 ? 1 : -1;
        const double step=.5*std::sqrt(jj-k*(k+sign));
        if (d==sign) return step*(2*k+sign)*Complex(g(0,1),sign*g(0,2));
        const double next=.5*std::sqrt(jj-(k+sign)*(k+2*sign));
        return step*next*Complex(g(1,1)-g(2,2),2*sign*g(1,2));
    }
}

Eigen::MatrixXcd detail::topResponse(const HermanWallis& h,int j,int delta)
{
    const int u=j+delta;
    Eigen::MatrixXcd out=Eigen::MatrixXcd::Zero(2*u+1,2*j+1);
    // The upper response multiplies the direction cosine from the left,
    // the lower from the right. Form both before squaring the amplitude.
    for (int k=-j;k<=j;++k) for (int q=-1;q<=1;++q) {
        const int kp=k+q;
        const double c=dipoleCoupling(j,k,q,delta);
        if (!c) continue;
        for (int d=-2;d<=2;++d) {
            const auto component=[&](const HermanWallis::Tensor& t,int J,int K,int step) {
                if (!q) return c*quadratic(t[0],J,K,step);
                return (-c/std::sqrt(2.))*(double(q)*quadratic(t[1],J,K,step)
                    +Complex(0.,1.)*quadratic(t[2],J,K,step));
            };
            if (std::abs(kp+d)<=u) out(u+kp+d,j+k)+=component(h.upper,u,kp,d);
            if (std::abs(k+d)<=j) out(u+kp,j+k+d)+=component(h.lower,j,k+d,-d);
        }
    }
    return out;
}
}
