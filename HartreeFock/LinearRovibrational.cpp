#include "LinearRovibrational.h"
#include "Constants.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>

namespace HartreeFock {
namespace {
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    using Eigen::Vector3d;
    using Eigen::Vector4d;

    struct State {
        int l, inversion;
        double B, q;

        double term(int j,int parity,double D) const
        {
            const double jj=j*(j+1.), x=jj-l*l;
            if (B-.5*std::abs(q)<=2.*D*x)
                throw std::domain_error("Rotational expansion turns over. Reduce the J cutoff.");
            return x*(B-D*x)-.5*parity*q*jj;
        }
    };

    // Squared rank-one Clebsch-Gordan coefficient
    // |<J,l;1,delta_l|J+delta_J,l+delta_l>|^2.
    double angularWeight(double j,double l,int dl,int dj)
    {
        const double g=2.*j+1.;
        if (dj>0) return dl ? (j+1.+dl*l)*(j+2.+dl*l)/(2.*(j+1.)*g)
                             : ((j+1.)*(j+1.)-l*l)/((j+1.)*g);
        if (dj<0) return dl ? (j-dl*l)*(j-1.-dl*l)/(2.*j*g) : (j*j-l*l)/(j*g);
        return dl ? (j-dl*l)*(j+1.+dl*l)/(2.*j*(j+1.)) : l*l/(j*(j+1.));
    }

    // Real generator i L_z = a_x^dagger a_y - a_y^dagger a_x.
    // It preserves total quanta so no intermediate shells are missing.
    MatrixXd generator(const AnharmonicSpectrum& s)
    {
        using Key=std::array<int,4>;
        std::map<Key,int> row;
        const auto key=[&](int i) { return Key{s.basis(i,0),s.basis(i,1),s.basis(i,2),s.basis(i,3)}; };
        for (int i=0;i<s.basis.rows();++i)
            if (!row.emplace(key(i),i).second) throw std::invalid_argument("Duplicate product state.");
        const auto& c=s.coefficients;
        MatrixXd result=MatrixXd::Zero(c.rows(),c.cols());
        for (int i=0;i<c.rows();++i) {
            Key k=key(i);
            if (!k[1]) continue;
            const double a=std::sqrt((k[0]+1.)*k[1]);
            ++k[0];
            --k[1];
            const auto it=row.find(k);
            if (it==row.end()) throw std::invalid_argument("Incomplete bending multiplet.");
            result.row(it->second)+=a*c.row(i);
            result.row(i)-=a*c.row(it->second);
        }
        return result;
    }

    // Rotate only within degenerate eigenspaces. A Cartesian oscillator
    // product such as |2,0> is a mixture of |l|=0 and |l|=2. Taking the
    // nearest integer to its rms angular momentum is not sufficient.
    std::vector<State> resolve(const AnharmonicSpectrum& s,const LinearRovibrationalConstants& r,
                               bool equivalent,std::array<MatrixXd,3>& amplitudes)
    {
        const int n=int(s.levels.size());
        const MatrixXd lc=generator(s);
        const MatrixXd numbers=s.basis.cast<double>();
        VectorXd odd=VectorXd::Zero(numbers.rows());
        if (equivalent)
            for (int k=0;k<odd.size();++k) odd[k]=(s.basis(k,0)+s.basis(k,1)+s.basis(k,3))%2;

        std::vector<State> states;
        for (int i=0;i<n;) {
            int end=i+1;
            while (end<n && s.levels[end].energyCm-s.levels[i].energyCm<=1.e-8) ++end;
            const int count=end-i;
            MatrixXd c=s.coefficients.middleCols(i,count);
            const auto l=lc.middleCols(i,count);
            // The commuting inversion projector separates accidental g/u
            // coincidences without disturbing the integer l^2 eigenvalues.
            MatrixXd op=l.transpose()*l;
            if (equivalent) op.noalias()+=.25*c.transpose()*(odd.asDiagonal()*c);
            VectorXd labels=op.diagonal();
            if (count>1 && (op-labels.asDiagonal().toDenseMatrix()).norm()>1.e-9) {
                Eigen::SelfAdjointEigenSolver<MatrixXd> solver(op);
                if (solver.info()!=Eigen::Success) throw std::runtime_error("Bending symmetry resolution failed.");
                labels=solver.eigenvalues();
                const auto& rotation=solver.eigenvectors();
                c=(c*rotation).eval();
                for (auto& a:amplitudes) {
                    a.middleRows(i,count)=(rotation.transpose()*a.middleRows(i,count)).eval();
                    a.middleCols(i,count)=(a.middleCols(i,count)*rotation).eval();
                }
            }
            for (int k=0;k<count;++k) {
                const int ell=int(std::sqrt((std::max)(0.,std::round(labels[k]))));
                const double residue=labels[k]-ell*ell;
                const int inversion=equivalent && residue>.125 ? -1 : 1;
                if (std::abs(residue-(inversion<0 ? .25 : 0.))>1.e-5)
                    throw std::domain_error("VCI level "+std::to_string(i+k)+
                        " lacks linear bending or exchange symmetry (label "+std::to_string(labels[k])+").");
                const Vector4d occupation=numbers.transpose()*c.col(k).array().square().matrix();
                const double B=r.equilibriumB-r.alpha.dot(occupation+Vector4d::Constant(.5));
                const double q=ell==1 ? .5*r.doublingQ*(occupation[0]+occupation[1]+1.) : 0.;
                if (!(B>.5*std::abs(q))) throw std::domain_error("Unphysical vibration-rotation constant.");
                states.push_back({ell,inversion,B,q});
            }
            i=end;
        }
        return states;
    }
}

LinearRovibrationalConstants LinearRotorConstants(const NormalModes& m,const AnharmonicField& f)
{
    const auto& w=f.frequenciesCm;
    if (m.rotor!=Rotor::Linear || m.massesU.size()!=3 || !m.massesU.allFinite() ||
        m.massesU.minCoeff()<=0. || m.modes.rows()!=9 || m.modes.cols()!=4 || !m.modes.allFinite() ||
        !m.axes.allFinite() || !m.rotationalCm.allFinite() || m.rotationalCm[1]<=0. ||
        !m.rotationalCm.isApprox(Vector3d(0.,m.rotationalCm[1],m.rotationalCm[1]),1.e-8) ||
        w.size()!=4 || !w.allFinite() || w.minCoeff()<=0. || std::abs(w[0]-w[1])>1.e-6 ||
        f.cubicCm.rows()!=4 || f.cubicCm.cols()!=16 || !f.cubicCm.allFinite() ||
        (!f.modes.empty() && f.modes!=std::vector<int>{0,1,2,3}))
        throw std::invalid_argument("Expected four ordered modes of a linear triatomic and a cubic field.");
    for (int a=1;a<3;++a)
        if (f.coriolis[a].rows()!=4 || f.coriolis[a].cols()!=4 || !f.coriolis[a].allFinite())
            throw std::invalid_argument("Set the field's vibrational angular momentum before resolving rotation.");

    // Unit mass-weighted equilibrium vector. Its projection rho_s on
    // stretch s equals (dI/dQ_s)/(2 sqrt(I_e)). Work entirely in cm^-1.
    Vector3d positions(-1.,0.,1.);
    positions.array()-=positions.dot(m.massesU)/m.massesU.sum();
    positions.array()*=m.massesU.array().sqrt();
    positions.normalize();
    LinearRovibrationalConstants result;
    const double B=result.equilibriumB=m.rotationalCm[1], bend=.5*(w[0]+w[1]);
    double norm=0.;
    for (int s=2;s<4;++s) {
        double rho=0.;
        for (int i=0;i<3;++i)
            rho+=positions[i]*m.axes.col(0).dot(m.modes.col(s).segment<3>(3*i));
        norm+=rho*rho;
        const double v=w[s], gap=v*v-bend*bend;
        double z2=0.;
        for (int a=1;a<3;++a)
            z2+=.5*f.coriolis[a].row(s).head<2>().squaredNorm();
        if (std::abs(gap)<1.e-6*v*v && z2>1.e-16)
            throw std::domain_error("Resonant stretch-bend Coriolis interaction requires coupled levels.");
        // First-order vibration-rotation constants for a linear molecule.
        // The inverse inertia contributes the quadratic stretch term.
        // The displacement of the mean geometry is set by the cubic
        // potential in dimensionless q. The remaining terms are second
        // order in the stretch-bend Coriolis interaction.
        result.alpha[s]-=6.*B*B*rho*rho/v;
        for (int k=0;k<4;++k)
            result.alpha[k]-=B*std::sqrt(2.*B/v)*rho*f.cubicCm(s,5*k)/v;
        if (z2>1.e-16) {
            result.alpha[s]-=2.*B*B/v*z2*(3.*v*v+bend*bend)/gap;
            const double q=2.*B*B/bend*z2*(v*v+3.*bend*bend)/gap;
            result.alpha.head<2>().array()+=.5*q;
            result.doublingQ+=q;
        }
        // Relax the harmonic stretches in the centrifugal potential.
        result.distortionD+=4.*B*B*B*rho*rho/(v*v);
    }
    if (std::abs(norm-1.)>1.e-7 || !result.alpha.allFinite() || !std::isfinite(result.distortionD))
        throw std::invalid_argument("The two stretches must span the equilibrium molecular axis.");
    return result;
}

std::vector<LinearRovibrationalLine> LinearRovibrationalBands(
    const NormalModes& m,const AnharmonicField& f,const AnharmonicSpectrum& s,
    double temperatureK,bool equivalent,int maxLowerJ)
{
    const auto r=LinearRotorConstants(m,f);
    const double kT=temperatureK*BoltzmannHartreePerK*Spectral::wavenumberPerHartree;
    const int n=int(s.levels.size());
    if (!(temperatureK>=0. && std::isfinite(kT)) || maxLowerJ< -1 || maxLowerJ>100000 ||
        !n || n>maxAnharmonicStates || s.basis.cols()!=4 || s.basis.rows()<n ||
        s.basis.rows()>maxVCIBasisStates || s.basis.minCoeff()<0 || s.basis.maxCoeff()>16 ||
        s.coefficients.rows()!=s.basis.rows() || s.coefficients.cols()!=n || !s.coefficients.allFinite() ||
        (equivalent && std::abs(m.massesU[0]-m.massesU[2])>1.e-8))
        throw std::invalid_argument("Invalid linear VCI basis, end masses, temperature or J range.");
    for (int i=0;i<n;++i)
        if (!std::isfinite(s.levels[i].energyCm) || (i && s.levels[i].energyCm<s.levels[i-1].energyCm))
            throw std::invalid_argument("VCI energies must be finite and sorted.");
    // Transform signed amplitudes with the states. Their squared norms
    // include the VCI populations and stimulated emission exactly once.
    std::array<MatrixXd,3> amplitudes;
    for (auto& a:amplitudes) a.setZero(n,n);
    double total=0.;
    for (const auto& t:s.lines) {
        if (t.lower<0 || t.upper>=n || t.lower>=t.upper || !(t.weight>=0.) ||
            !std::isfinite(t.weight) || !t.dipole.allFinite() || !(t.dipole.norm()>0.))
            throw std::invalid_argument("Invalid VCI transition.");
        const Vector3d mu=t.dipole.normalized()*std::sqrt(t.weight);
        for (int a=0;a<3;++a) amplitudes[a](t.upper,t.lower)=mu[a];
        total+=t.weight;
    }
    const auto states=resolve(s,r,equivalent,amplitudes);
    std::vector<LinearRovibrationalLine> lines;
    double retained=0.;
    for (int i=0;i<n;++i) for (int h=i+1;h<n;++h) {
        double area=0.;
        for (const auto& a:amplitudes) area+=a(h,i)*a(h,i);
        if (area<=1.e-18*total/n) continue;
        const auto& lower=states[i];
        const auto& upper=states[h];
        const int dl=upper.l-lower.l;
        if (std::abs(dl)>1 || (equivalent && lower.inversion==upper.inversion)) continue;
        const double origin=s.levels[h].energyCm-s.levels[i].energyCm;
        // Automatic cutoff uses the smallest effective B and allows a
        // factor of two for distortion below the quartic turnover.
        const double last=maxLowerJ<0 ? lower.l+1.+std::sqrt(64.*kT/(lower.B-.5*std::abs(lower.q))) : maxLowerJ;
        if (last>100000.) throw std::length_error("Population exceeds the rotational J limit.");
        const int first=lower.l+int(equivalent && !lower.l && lower.inversion<0);
        const int limit=kT>0. ? int(std::ceil(last)) : first;
        if (maxLowerJ>=0 && maxLowerJ<first) throw std::invalid_argument("J cutoff excludes a populated VCI state.");
        const double reference=lower.term(first,lower.q<0. ? -1 : 1,r.distortionD);
        const auto start=lines.size();
        double sum=0.;
        for (int j=first;j<=limit;++j) for (int p:{1,-1}) {
            // For spin-zero equivalent ends total inversion parity
            // p*(-1)^J must match vibrational g/u. Sigma states are e.
            if ((!lower.l && p<0) || (equivalent && p*(j%2 ? -1 : 1)!=lower.inversion)) continue;
            const double e=lower.term(j,p,r.distortionD);
            const double population=(2.*j+1.)*(kT>0. ? std::exp(-(e-reference)/kT) : 1.);
            if (!population) continue;
            for (int dj=-1;dj<=1;++dj) {
                const int u=j+dj, parity=dj ? p : -p;
                if (u<upper.l || (!j && !u) || (!upper.l && parity<0)) continue;
                const double factor=angularWeight(j,lower.l,dl,dj);
                if (!(factor>0.)) continue;
                const double nu=origin+upper.term(u,parity,r.distortionD)-e;
                if (!(nu>0.)) continue;
                // Include transition frequency and stimulated emission
                // in the relative branch weights, then restore VCI area.
                const double weight=population*factor*nu*(kT>0. ? -std::expm1(-nu/kT) : 1.);
                if (weight>0.) {
                    lines.push_back({i,h,j,u,lower.l,upper.l,nu,weight,p,parity});
                    sum+=weight;
                }
            }
        }
        if (!(sum>0. && std::isfinite(sum)))
            throw std::domain_error("No allowed positive-frequency lines in a populated VCI band.");
        for (auto k=start;k<lines.size();++k) lines[k].weight*=area/sum;
        retained+=area;
    }
    if (std::abs(retained-total)>1.e-10*total)
        throw std::domain_error("VCI transition strengths violate linear or exchange symmetry.");
    return lines;
}
}
