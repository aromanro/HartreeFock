#include "IsotopicField.h"
#include "Constants.h"
#include <Eigen/Geometry>
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace HartreeFock {
namespace {
    using Eigen::Matrix3d;
    using Eigen::MatrixXd;
    using Eigen::Vector3d;
    using Eigen::Vector4d;
    using Eigen::VectorXd;
    using Spectral::wavenumberPerHartree;

    void require(bool valid)
    {
        if (!valid)
            throw std::invalid_argument("Expected a complete, stable, linear triatomic field with two bends then two stretches.");
    }

    void validate(const NormalModes& m, const AnharmonicField& f,double bendTolerance=1.e-6)
    {
        require(m.rotor==Rotor::Linear && m.massesU.size()==3 && m.massesU.allFinite() &&
            m.massesU.minCoeff()>0. && m.modes.rows()==9 && m.modes.cols()==4 && m.modes.allFinite() &&
            (m.modes.transpose()*m.modes).isApprox(Eigen::Matrix4d::Identity(),1.e-8) &&
            m.frequenciesCm.size()==4 && m.frequenciesCm.allFinite() && m.frequenciesCm.minCoeff()>0. &&
            std::abs(m.frequenciesCm[1]-m.frequenciesCm[0])<bendTolerance*m.frequenciesCm[0] &&
            m.frequenciesCm[1]<m.frequenciesCm[2] && m.frequenciesCm[2]<m.frequenciesCm[3] &&
            (f.modes.empty() || f.modes==std::vector<int>{0,1,2,3}) &&
            f.frequenciesCm.size()==4 && m.frequenciesCm.isApprox(f.frequenciesCm,1.e-10));
        // Check the symmetry assumed by the directional derivative contractions.
        auto tensor=[](const MatrixXd& t,int order,bool dipole) {
            const int count=1<<(2*order);
            require(t.rows()==(dipole ? 3 : order==3 ? 4 : 16) &&
                t.cols()==(dipole ? count : 16) && t.allFinite());
            for (int i=0;i<count;++i) {
                for (int j=1;j<order;++j) {
                    // Exchanging adjacent indices generates all permutations.
                    const int s=2*(j-1), diff=((i>>s)^(i>>(s+2)))&3;
                    const int k=i^(diff<<s)^(diff<<(s+2));
                    for (int a=0;a<(dipole ? 3 : 1);++a) {
                        const double x=dipole ? t(a,i) : t(i/16,i%16);
                        const double y=dipole ? t(a,k) : t(k/16,k%16);
                        require(std::abs(x-y)<=1.e-10*(1.+std::abs(x)));
                    }
                }
            }
        };
        tensor(f.cubicCm,3,false);
        tensor(f.quarticCm,4,false);
        tensor(f.dipole1,1,true);
        tensor(f.dipole2,2,true);
        tensor(f.dipole3,3,true);
    }

    // Product in the flattened tensor order used by AnharmonicField.
    VectorXd product(const Vector4d& a,const VectorXd& b)
    {
        VectorXd p(4*b.size());
        for (int i=0;i<4;++i) p.segment(i*b.size(),b.size())=a[i]*b;
        return p;
    }

    MatrixXd tensorProduct(const MatrixXd& a,const MatrixXd& b)
    {
        const auto n=b.rows();
        MatrixXd result(a.rows()*n,a.cols()*n);
        for (int i=0;i<a.rows();++i) for (int j=0;j<a.cols();++j)
            result.block(i*n,j*n,n,n)=a(i,j)*b;
        return result;
    }

    void complete(NormalModes& m,AnharmonicField& f)
    {
        SetVibrationalAngularMomentum(f,m);
        const VectorXd root=(m.frequenciesCm/wavenumberPerHartree).cwiseSqrt();
        m.dipoleDerivatives=f.dipole1*root.asDiagonal();
        m.intensities=m.dipoleDerivatives.colwise().squaredNorm().transpose();
        m.intensitiesKmPerMol=IRKmPerMolFactor*m.intensities;
        require(m.intensitiesKmPerMol.allFinite());
    }

    struct Derivatives {
        double cubic=0.,quartic=0.;
        Vector3d mu1=Vector3d::Zero(),mu2=Vector3d::Zero(),mu3=Vector3d::Zero();
    };

    struct ChangeOfFrame {
        const AnharmonicField& source;
        Vector3d axis, lever, mu0;
        Matrix3d centered;
        MatrixXd project, displace;

        Derivatives along(const Vector4d& direction) const
        {
            // A line t*direction in the new dimensionless normal coordinates
            // can rotate the old Eckart frame when the end masses differ.
            // R(t) maps the old-mass-weighted molecular axis back onto axis,
            // with no twist. The matrices below are Taylor coefficients of
            // Rodrigues' rotation through t^3 for the vector axis + t*u.
            const VectorXd dx=displace*direction;
            const Eigen::Map<const Matrix3d> delta(dx.data());
            const Vector3d u=delta*lever;
            const double a=u.dot(axis);
            const Vector3d v=u-a*axis;
            const Matrix3d K=axis*v.transpose()-v*axis.transpose();
            const Matrix3d K2=K*K;
            const Matrix3d R2=.5*K2-a*K;
            const Matrix3d R3=(a*a-.5*v.squaredNorm())*K-a*K2;

            // Project R(t)*(centered+t*delta)-centered in the parent frame.
            // Any translation drops out because the parent modes are internal.
            const auto q=[&](const Matrix3d& x)->Vector4d {
                return project*Eigen::Map<const VectorXd>(x.data(),9);
            };
            const Vector4d q1=q(delta+K*centered);
            const Vector4d q2=q(K*delta+R2*centered);
            const Vector4d q3=q(R2*delta+R3*centered);
            const auto p11=product(q1,q1), p12=product(q1,q2);
            const auto& f=source;
            const auto w=f.frequenciesCm.asDiagonal();
            Derivatives d;
            d.cubic=6.*q1.dot(w*q2)+q1.dot(f.cubicCm*p11);
            d.quartic=24.*q1.dot(w*q3)+12.*q2.dot(w*q2)+12.*q2.dot(f.cubicCm*p11)+p11.dot(f.quarticCm*p11);

            // The dipole is a Cartesian vector. Rotate back with R(t)^T.
            const Vector3d p1=f.dipole1*q1;
            const Vector3d p2=f.dipole1*q2+.5*f.dipole2*p11;
            const Vector3d p3=f.dipole1*q3+f.dipole2*p12+f.dipole3*product(q1,p11)/6.;
            d.mu1=p1-K*mu0;
            d.mu2=2.*(p2-K*p1+R2.transpose()*mu0);
            d.mu3=6.*(p3-K*p2+R2.transpose()*p1+R3.transpose()*mu0);
            return d;
        }

        void transform(AnharmonicField& out) const
        {
            // Polarize the homogeneous directional derivatives. All operations
            // act on Taylor coefficients, with no numerical step parameter.
            for (int n=1;n<=4;++n) {
                const int factorial=n==4 ? 24 : n==3 ? 6 : n;
                for (int index=0;index<(1<<(2*n));++index) {
                    std::array<int,4> modes{};
                    for (int i=0;i<n;++i) modes[i]=(index>>(2*(n-i-1)))&3;
                    if (!std::is_sorted(modes.begin(),modes.begin()+n)) continue;
                    double energy=0.;
                    Vector3d mu=Vector3d::Zero();
                    // Overall sign reversals contribute equally.
                    const int count=1<<(n-1);
                    for (int mask=0;mask<count;++mask) {
                        Vector4d direction=Vector4d::Zero();
                        double sign=1.;
                        for (int i=0;i<n;++i) {
                            const int s=mask&(1<<i) ? -1 : 1;
                            direction[modes[i]]+=s;
                            sign*=s;
                        }
                        const auto d=along(direction);
                        if (n>=3) energy+=sign*(n==3 ? d.cubic : d.quartic);
                        if (n<=3) mu+=sign*(n==1 ? d.mu1 : n==2 ? d.mu2 : d.mu3);
                    }
                    require(std::isfinite(energy) && mu.allFinite());
                    do {
                        int k=0;
                        for (int i=0;i<n;++i) k=4*k+modes[i];
                        if (n>=3) (n==3 ? out.cubicCm : out.quarticCm)(k/16,k%16)=energy/(count*factorial);
                        if (n<=3) (n==1 ? out.dipole1 : n==2 ? out.dipole2 : out.dipole3).col(k)=mu/(count*factorial);
                    } while (std::next_permutation(modes.begin(),modes.begin()+n));
                }
            }
        }
    };
}

IsotopicField ReweightLinearTriatomic(const Eigen::VectorXd& x,const NormalModes& ref,
    const AnharmonicField& field,const Eigen::VectorXd& masses,const Eigen::Vector3d& mu0)
{
    validate(ref,field);
    require(x.size()==9 && x.allFinite() && masses.size()==3 && masses.allFinite() &&
        masses.minCoeff()>0. && mu0.allFinite());
    const Eigen::Map<const Matrix3d> positions(x.data());
    const Vector3d axis=(positions.col(2)-positions.col(0)).normalized();
    const Matrix3d centered=positions.colwise()-Vector3d(positions*ref.massesU/ref.massesU.sum());
    const Vector3d z=centered.transpose()*axis;
    require(z[0]<z[1] && z[1]<z[2] && (centered-axis*z.transpose()).norm()<=1.e-9*z.norm());
    const Vector3d mz=ref.massesU.cwiseProduct(z);
    ChangeOfFrame frame{field,axis,mz/mz.dot(z),mu0,centered};
    frame.project=ref.modes.transpose();
    Systems::Molecule geometry;
    geometry.atoms.resize(3);
    for (int i=0;i<3;++i) {
        geometry.atoms[i].position={x[3*i],x[3*i+1],x[3*i+2]};
        frame.project.middleCols(3*i,3)*=std::sqrt(ref.massesU[i]*ElectronMassesPerU);
        require((ref.modes.block<3,2>(3*i,0).transpose()*axis).norm()<1.e-8);
        for (int j=2;j<4;++j)
            require(axis.cross(ref.modes.col(j).segment<3>(3*i)).norm()<1.e-8);
    }
    require((frame.project.leftCols(3)+frame.project.middleCols(3,3)+frame.project.rightCols(3)).norm()
        <=1.e-8*frame.project.norm());
    require((z[0]*frame.project.topLeftCorner(2,3)+z[1]*frame.project.block(0,3,2,3)+
        z[2]*frame.project.topRightCorner(2,3)).norm()<=1.e-8*frame.project.norm()*z.norm());

    // H = sqrt(M) L omega^2 L^T sqrt(M) in Cartesian atomic units.
    const VectorXd omega=field.frequenciesCm/wavenumberPerHartree;
    const MatrixXd hessian=frame.project.transpose()*omega.cwiseAbs2().asDiagonal()*frame.project;
    IsotopicField result;
    auto& m=result.modes;
    m=AnalyzeVibrations(geometry,hessian,{},masses);
    require(m.rotor==Rotor::Linear && m.frequenciesCm.minCoeff()>0. &&
        std::abs(m.frequenciesCm[0]-m.frequenciesCm[1])<1.e-6*m.frequenciesCm[0]);
    // Keep the original transverse axes in the degenerate bend space. The
    // stretch signs remain continuous for small changes in the masses.
    m.axes.col(0)=axis;
    m.axes.col(1)=ref.modes.col(0).head<3>().normalized();
    m.axes.col(2)=axis.cross(m.axes.col(1));
    const MatrixXd bends=m.modes.leftCols(2);
    m.modes.leftCols(2)=bends*(bends.transpose()*ref.modes.leftCols(2));
    for (int i=0;i<2;++i) m.modes.col(i).normalize();
    for (int i=2;i<4;++i) if (m.modes.col(i).dot(ref.modes.col(i))<0.) m.modes.col(i)*=-1.;
    for (int i=0;i<3;++i)
        m.cartesianModes.middleRows(3*i,3)=m.modes.middleRows(3*i,3)/std::sqrt(masses[i]*ElectronMassesPerU);

    auto& f=result.field;
    f=field;
    f.frequenciesCm=m.frequenciesCm;
    validate(m,f);
    frame.project=omega.cwiseSqrt().asDiagonal()*frame.project;
    const VectorXd root=(m.frequenciesCm/wavenumberPerHartree).cwiseSqrt();
    frame.displace=m.cartesianModes*root.cwiseInverse().asDiagonal();
    frame.transform(f);
    complete(m,f);
    return result;
}

IsotopicField SymmetrizeLinearTriatomic(const VectorXd& x,const NormalModes& ref,const AnharmonicField& source)
{
    validate(ref,source,.01);
    require(x.size()==9 && x.allFinite());
    const Vector3d span=x.tail<3>()-x.head<3>();
    const double r=.5*span.norm(),a=ref.massesU[0],b=ref.massesU[1];
    if (a!=ref.massesU[2] || !(r>0.) ||
        (.5*(x.head<3>()+x.tail<3>())-x.segment<3>(3)).norm()>1.e-4*r)
        throw std::invalid_argument("Equivalent terminal atoms and a centered linear geometry are required.");

    IsotopicField result{ref,source};
    auto& m=result.modes;
    auto& f=result.field;
    const Vector3d z=span.normalized(), first=ref.modes.col(0).head<3>();
    const Vector3d transverse=(first-z.dot(first)*z).normalized();
    m.axes.col(0)=z;
    m.axes.col(1)=transverse;
    m.axes.col(2)=z.cross(transverse);
    m.modes.setZero();
    // The four directions are fixed by symmetry and rigid projection.
    // Enforce a right-handed transverse pair, including in the tensors.
    for (int i=0;i<3;++i) {
        const double p=i==1 ? -std::sqrt(2.*a/(2.*a+b)) : std::sqrt(.5*b/(2.*a+b));
        m.modes.block<3,2>(3*i,0)=p*m.axes.rightCols(2);
        m.modes.block<3,1>(3*i,2)=(i-1)*std::sqrt(.5)*z;
        m.modes.block<3,1>(3*i,3)=p*z;
    }
    const MatrixXd overlap=ref.modes.transpose()*m.modes;
    if (!(overlap.diagonal().cwiseAbs().minCoeff()>.9999))
        throw std::invalid_argument("Expected transverse bends, symmetric stretch and antisymmetric stretch.");
    const MatrixXd harmonic=overlap.transpose()*ref.frequenciesCm.cwiseAbs2().asDiagonal()*overlap;
    m.frequenciesCm=harmonic.diagonal().cwiseSqrt();
    m.frequenciesCm[0]=m.frequenciesCm[1]=std::sqrt(.5*(harmonic(0,0)+harmonic(1,1)));
    m.zpeHartree=.5*m.frequenciesCm.sum()/wavenumberPerHartree;
    m.rigidRank=5;
    m.centerBohr=.5*(x.head<3>()+x.tail<3>());
    const double I=2.*a*ElectronMassesPerU*r*r;
    const double B=wavenumberPerHartree/(2.*I);
    m.moments<<0.,I,I;
    m.rotationalCm<<0.,B,B;
    m.cartesianModes=m.modes;
    for (int i=0;i<3;++i) m.cartesianModes.middleRows(3*i,3)/=std::sqrt(m.massesU[i]*ElectronMassesPerU);

    const MatrixXd change=ref.frequenciesCm.cwiseSqrt().asDiagonal()*overlap*
        m.frequenciesCm.cwiseSqrt().cwiseInverse().asDiagonal();
    f.frequenciesCm=m.frequenciesCm;
    f.cubicCm.setZero();
    f.quarticCm.setZero();
    f.dipole1.setZero();
    f.dipole2.setZero();
    f.dipole3.setZero();
    // Six equally spaced azimuths integrate every angular harmonic through
    // degree four exactly. Include both reflections in a vertical plane and
    // reversal of the molecular axis (which exchanges the terminal atoms).
    for (int i=0;i<6;++i) for (int ySign:{-1,1}) for (int zSign:{-1,1}) {
        const double t=std::acos(-1.)*i/3.,c=std::cos(t),s=std::sin(t);
        Matrix3d rotation;
        rotation<<zSign,0.,0., 0.,c,-ySign*s, 0.,s,ySign*c;
        const Matrix3d cart=m.axes*rotation*m.axes.transpose();
        MatrixXd modal=MatrixXd::Identity(4,4);
        modal.topLeftCorner(2,2)=rotation.bottomRightCorner(2,2);
        modal(3,3)=zSign;
        const MatrixXd transform=change*modal;
        const MatrixXd pair=tensorProduct(transform,transform);
        f.cubicCm+=transform.transpose()*source.cubicCm*pair/24.;
        f.quarticCm+=pair.transpose()*source.quarticCm*pair/24.;
        f.dipole1+=cart.transpose()*source.dipole1*transform/24.;
        f.dipole2+=cart.transpose()*source.dipole2*pair/24.;
        f.dipole3+=cart.transpose()*source.dipole3*tensorProduct(transform,pair)/24.;
    }
    validate(m,f);
    complete(m,f);
    return result;
}
}
