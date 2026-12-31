#include "WaterCoupling.h"
#include "Constants.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>

namespace HartreeFock {
namespace {
    using Eigen::Vector3d;
    using Eigen::Matrix3d;
    using Eigen::MatrixXd;

    void check(const std::atomic_bool* stop) {
        if (stop && *stop) throw std::runtime_error("Water spectrum cancelled.");
    }

    // Keep atom order arbitrary. With three atoms, the remaining two
    // indices follow the oxygen cyclically.
    int oxygenIndex(const Eigen::VectorXd& mass) {
        if (mass.size()!=3 || !mass.allFinite()) return -1;
        for (int i=0;i<3;++i) {
            const double h=mass[(i+1)%3];
            if (std::abs(mass[i]-15.99491461957)<=1.e-3 &&
                std::abs(h-1.00782503223)<=1.e-3 && h==mass[(i+2)%3]) return i;
        }
        return -1;
    }

    // Determine the antisymmetric stretch by rotating the mass-weighted
    // displacements by pi and interchanging the H atoms. Frequency order
    // and the signs of both the modes and principal axes are immaterial.
    int oddMode(const NormalModes& m,const AnharmonicField& f) {
        const int o=oxygenIndex(m.massesU);
        if (o<0 || m.rotor!=Rotor::Asymmetric || m.exchangeAxis<0 || m.exchangeAxis>1 ||
            !m.axes.allFinite() || !(m.axes.transpose()*m.axes).isIdentity(1.e-8) ||
            m.modes.rows()!=9 || m.modes.cols()!=3 || !m.modes.allFinite() ||
            !(m.modes.transpose()*m.modes).isIdentity(1.e-7) ||
            m.frequenciesCm.size()!=3 || !m.frequenciesCm.allFinite() || m.frequenciesCm.minCoeff()<=0. ||
            f.frequenciesCm.size()!=3 || (!f.modes.empty() && f.modes.size()!=3))
            throw std::invalid_argument("Water rotation requires all three modes of symmetric H2-16O.");
        const auto axis=m.axes.col(m.exchangeAxis);
        const Eigen::Matrix3d turn=2.*axis*axis.transpose()-Eigen::Matrix3d::Identity();
        int odd=-1;
        std::array<bool,3> used{};
        for (int i=0;i<3;++i) {
            const int k=f.modes.empty() ? i : f.modes[i];
            if (k<0 || k>=3 || used[k] || !(std::abs(f.frequenciesCm[i]-m.frequenciesCm[k])<1.e-6))
                throw std::invalid_argument("Water field and rotor modes do not match.");
            used[k]=true;
            const Eigen::Map<const Eigen::Matrix3d> mode(m.modes.col(k).data());
            Eigen::Matrix3d image=turn*mode;
            image.col((o+1)%3).swap(image.col((o+2)%3));
            const double overlap=(mode.array()*image.array()).sum();
            if (std::abs(overlap)<.9999 || (overlap<0. && odd>=0))
                throw std::domain_error("Water normal modes do not have well-defined proton exchange symmetry.");
            if (overlap<0.) odd=i;
        }
        if (odd<0) throw std::domain_error("Missing antisymmetric water stretch.");
        return odd;
    }

    void checkVCI(const AnharmonicSpectrum& s) {
        const int n=int(s.levels.size());
        if (n<=0 || n>maxAnharmonicStates || s.basis.cols()!=3 || s.basis.rows()<n ||
            s.basis.rows()>maxVCIBasisStates || s.basis.minCoeff()<0 || s.basis.maxCoeff()>16 ||
            s.coefficients.rows()!=s.basis.rows() || s.coefficients.cols()!=n || !s.coefficients.allFinite() ||
            (s.coefficients.colwise().squaredNorm().array()-1.).abs().maxCoeff()>1.e-7)
            throw std::invalid_argument("Invalid water VCI basis or coefficients.");
    }

    // Apply each dimensionless q_i to all VCI states. Include products
    // one shell above the VCI cutoff: <q_i q_j> = <q_i psi | q_j psi>
    // would otherwise lose the raising contribution at the boundary.
    std::array<MatrixXd,3> displacedStates(const AnharmonicSpectrum& s) {
        using Key=std::array<int,3>;
        const auto key=[&](Eigen::Index i) {return Key{s.basis(i,0),s.basis(i,1),s.basis(i,2)};};
        std::map<Key,Eigen::Index> index;
        const auto count=s.basis.rows();
        for (Eigen::Index i=0;i<count;++i)
            if (!index.emplace(key(i),i).second) throw std::invalid_argument("Duplicate water VCI product.");
        for (Eigen::Index i=0;i<count;++i) for (int k=0;k<3;++k) {
            auto next=key(i);
            ++next[k];
            index.try_emplace(next,index.size());
        }
        std::array<MatrixXd,3> q;
        for (int k=0;k<3;++k) {
            q[k].setZero(index.size(),s.coefficients.cols());
            for (Eigen::Index i=0;i<count;++i) {
                auto next=key(i);
                const int v=next[k]++;
                q[k].row(index.at(next))+=std::sqrt(.5*(v+1))*s.coefficients.row(i);
                if (!v) continue;
                next[k]-=2;
                if (!index.count(next)) throw std::invalid_argument("Missing lower water VCI product.");
                q[k].row(index.at(next))+=std::sqrt(.5*v)*s.coefficients.row(i);
            }
        }
        return q;
    }

    std::vector<RotationalLine> contour(NormalModes m,bool odd,bool flip,double origin,
        double temperatureK,const RotorModel& rotor,const std::atomic_bool* cancel) {
        m.frequenciesCm=Eigen::VectorXd::Constant(1,origin);
        m.intensities=Eigen::VectorXd::Ones(1);
        m.dipoleDerivatives=m.axes.col(flip ? 1-m.exchangeAxis : m.exchangeAxis);
        // The total spatial exchange parity determines the proton spin
        // multiplicity. For an odd lower vibration the 1:3 weights swap.
        // Cached contours can move to another band origin. Apply photon
        // energy and stimulated emission once, at the final line position.
        return RotationalBands(m,temperatureK,cancel,odd ? 3. : 1.,odd ? 1. : 3.,
                               IRIntensityUnit::Relative,rotor,LinearPolarization::Displacement,
                               RotationalWeight::Angular);
    }
}

bool SupportsWaterRotation(const Systems::Molecule& m,const Eigen::VectorXd& massesU) {
    if (m.atoms.size()!=3 || m.ElectronsNumber()!=10 || m.alphaElectrons!=m.betaElectrons ||
        m.ElectricField.X!=0. || m.ElectricField.Y!=0. || m.ElectricField.Z!=0.) return false;
    int o=-1;
    for (int i=0;i<3;++i) {
        if (m.atoms[i].Z==8 && o<0) o=i;
        else if (m.atoms[i].Z!=1) return false;
    }
    if (o<0 || (massesU.size() && oxygenIndex(massesU)!=o)) return false;
    const auto x=CoordinatesBohr(m);
    const Vector3d a=x.segment<3>(3*((o+1)%3))-x.segment<3>(3*o);
    const Vector3d b=x.segment<3>(3*((o+2)%3))-x.segment<3>(3*o);
    const double r=.5*(a.norm()+b.norm());
    return r>0. && std::abs(a.norm()-b.norm())<=1.e-5*r &&
           (a+b).norm()>1.e-3*r && (a-b).norm()>1.e-3*r;
}

static std::array<Matrix3d,3> inertiaDerivatives(const NormalModes& m,const AnharmonicField& f,
    const Eigen::VectorXd& x) {
    if (x.size()!=9 || !x.allFinite() || !m.rotationalCm.allFinite() || m.rotationalCm.minCoeff()<=0.)
        throw std::invalid_argument("Provide the equilibrium water geometry and principal constants.");
    const Vector3d mass=m.massesU*ElectronMassesPerU;
    Matrix3d r=Eigen::Map<const Matrix3d>(x.data());
    const Vector3d center=r*mass/mass.sum();
    r.colwise()-=center;
    r=m.axes.transpose()*r*mass.cwiseSqrt().asDiagonal();
    const Matrix3d rr=r*r.transpose();
    const Matrix3d inertia=rr.trace()*Matrix3d::Identity()-rr;
    const Vector3d moments=(.5*Spectral::wavenumberPerHartree)*m.rotationalCm.cwiseInverse();
    if (!inertia.isApprox(moments.asDiagonal().toDenseMatrix(),1.e-7))
        throw std::invalid_argument("Water coordinates and principal moments do not match.");

    // In the mass-weighted Eckart frame the effective inertia for rotation
    // is (I0 + I1/2) I0^-1 (I0 + I1/2), with I1 linear in displacement.
    // Factor out sqrt(I0) and put U = I0^-1/2 (I1/2) I0^-1/2.
    // The remaining inverse is (1+U)^-2 = 1 - 2U + 3U^2 + O(q^3).
    const auto invRoot=moments.cwiseSqrt().cwiseInverse().eval();
    std::array<Matrix3d,3> u;
    for (int k=0;k<3;++k) {
        const int mode=f.modes.empty() ? k : f.modes[k];
        const double scale=std::sqrt(Spectral::wavenumberPerHartree/f.frequenciesCm[k]);
        const Matrix3d displacement=scale*m.axes.transpose()*Eigen::Map<const Matrix3d>(m.modes.col(mode).data());
        const Matrix3d product=r*displacement.transpose();
        if ((product-product.transpose()).norm()>1.e-7*r.norm()*displacement.norm())
            throw std::invalid_argument("Water displacements must satisfy the Eckart conditions.");
        const Matrix3d half=product.trace()*Matrix3d::Identity()-.5*(product+product.transpose());
        u[k]=invRoot.asDiagonal()*half*invRoot.asDiagonal();
    }
    return u;
}

MatrixXd WaterRotationalConstants(const NormalModes& m,const AnharmonicField& f,
    const AnharmonicSpectrum& s,const Eigen::VectorXd& x) {
    oddMode(m,f);
    checkVCI(s);
    const auto u=inertiaDerivatives(m,f,x);
    // C2v symmetry makes the state average diagonal in the equilibrium
    // frame. Keep off-diagonal inertia derivatives in U^2 before taking
    // that diagonal. VCI supplies both the mean shift and fluctuations.
    const auto q=displacedStates(s);
    MatrixXd constants(3,s.coefficients.cols());
    for (Eigen::Index v=0;v<constants.cols();++v) {
        const auto state=s.coefficients.col(v);
        Vector3d factor=Vector3d::Ones();
        for (int i=0;i<3;++i) {
            factor-=2.*state.dot(q[i].col(v).head(state.size()))*u[i].diagonal();
            for (int j=0;j<3;++j)
                factor+=3.*q[i].col(v).dot(q[j].col(v))*(u[i]*u[j]).diagonal();
        }
        constants.col(v)=m.rotationalCm.cwiseProduct(factor);
    }
    if (!constants.allFinite() || constants.minCoeff()<=0.)
        throw std::domain_error("Invalid vibrationally averaged water rotor.");
    return constants;
}

int WaterCoupling::lowerJLimit(double temperatureK,const NormalModes& m) const {
    constexpr int limit=48;
    const double c=m.rotationalCm[2];
    if (maxJ< -1 || maxJ>limit || !(c>0. && std::isfinite(c)) ||
        !(temperatureK>=0. && std::isfinite(temperatureK)))
        throw std::invalid_argument("Check water temperature, rotational constants and coupled J limit.");
    if (!temperatureK) return 0;
    if (maxJ>=0) return maxJ;
    // C*J^2 is a lower estimate for the rigid energy of shell J.
    // Target 16 kT, covering both directions of the old J=19/20
    // boundary even at room temperature. This is a population
    // heuristic, not a bound on errors in the coupled intensities.
    const double kT=temperatureK*BoltzmannHartreePerK*Spectral::wavenumberPerHartree;
    return int(std::clamp(std::ceil(std::sqrt(16.*kT/c)),20.,double(limit)));
}

std::vector<RotationalLine> WaterRovibrationalBands(const NormalModes& m,const AnharmonicField& f,
    const AnharmonicSpectrum& s,double temperatureK,const std::atomic_bool* cancel,
    IRIntensityUnit unit,std::optional<int> maxLowerJ,const Eigen::VectorXd& coordinatesBohr,
    const std::optional<WaterCoupling>& coupling) {
    check(cancel);
    const int odd=oddMode(m,f);
    const double kT=temperatureK*BoltzmannHartreePerK*Spectral::wavenumberPerHartree;
    const int n=int(s.levels.size());
    if (!(temperatureK>=0. && std::isfinite(kT)) || (maxLowerJ && (*maxLowerJ<0 || *maxLowerJ>96)) ||
        (unit!=IRIntensityUnit::Relative && unit!=IRIntensityUnit::KmPerMol))
        throw std::invalid_argument("Invalid water temperature, intensity unit or J range.");
    checkVCI(s);

    // Classify mixed states using the whole eigenvector. Overtones and
    // combinations carry the product of their mode exchange parities.
    std::vector<bool> antisymmetric(n);
    for (int k=0;k<n;++k) {
        double oddWeight=0.;
        for (Eigen::Index i=0;i<s.basis.rows();++i)
            if (s.basis(i,odd)%2) oddWeight+=s.coefficients(i,k)*s.coefficients(i,k);
        antisymmetric[k]=oddWeight>.5;
    }
    double origin=0.,total=0.,forbidden=0.;
    for (const auto& t:s.lines) {
        if (t.lower<0 || t.upper>=n || t.lower>=t.upper || !(t.weight>=0.) ||
            !(t.wavenumberCm>0.) || !std::isfinite(t.wavenumberCm) ||
            !std::isfinite(t.weight) || !t.dipole.allFinite() || !(t.dipole.norm()>0.))
            throw std::invalid_argument("Invalid water VCI transition.");
        const bool flip=antisymmetric[t.lower]!=antisymmetric[t.upper];
        const auto axis=m.axes.col(flip ? 1-m.exchangeAxis : m.exchangeAxis);
        const double projection=axis.dot(t.dipole.normalized());
        forbidden+=t.weight*(1.-projection*projection);
        total+=t.weight;
        origin=(std::max)(origin,t.wavenumberCm);
    }
    // Force the exactly allowed in-plane polarization rather than creating
    // spurious branches from finite-difference noise. Reject large leakage.
    if (!std::isfinite(total) || forbidden>1.e-4*total)
        throw std::domain_error("Water VCI transition dipoles violate exchange or planar symmetry.");
    if (!total) return {};
    const double scale=unit==IRIntensityUnit::KmPerMol ? IRKmPerMolFactor : 1.;
    if (!std::isfinite(total*scale)) throw std::overflow_error("Nonfinite water IR intensity.");
    const double budget=1.e-9*total/s.lines.size();
    MatrixXd constants;
    std::vector<bool> averaged(s.lines.size());
    if (coordinatesBohr.size()) {
        constants=WaterRotationalConstants(m,f,s,coordinatesBohr);
        // Avoid separate asymmetric-top solves for a tail of very weak
        // transitions. Bound it by integrated area, independent of how
        // many hot bands survive the requested vibrational cutoffs.
        std::vector<std::size_t> order(s.lines.size());
        std::iota(order.begin(),order.end(),std::size_t(0));
        std::sort(order.begin(),order.end(),[&](auto a,auto b){return s.lines[a].weight<s.lines[b].weight;});
        double cumulative=0.;
        for (auto k:order) {
            cumulative+=s.lines[k].weight;
            averaged[k]=cumulative>1.e-8*total;
        }
    }
    water::Contours coupled;
    if (coupling) {
        auto settings=*coupling;
        settings.maxJ=(std::min)(settings.lowerJLimit(temperatureK,m),maxLowerJ.value_or(96));
        const auto op=water::project(m,f,s,inertiaDerivatives(m,f,coordinatesBohr),settings,cancel);
        coupled=water::coupledBands(op,s,antisymmetric,kT,maxLowerJ,settings,cancel);
    }
    std::array<std::array<std::vector<RotationalLine>,2>,2> cache;
    std::vector<RotationalLine> result,band;
    for (std::size_t k=0;k<s.lines.size();++k) {
        check(cancel);
        const auto& t=s.lines[k];
        if (!t.weight) continue;
        const bool lower=antisymmetric[t.lower],flip=lower!=antisymmetric[t.upper];
        RotorModel rotor;
        rotor.maxLowerJ=maxLowerJ;
        const bool mixed=coupling && !t.lower && t.upper<int(coupled.size());
        if (mixed) {
            band=std::move(coupled[t.upper]);
        } else if (averaged[k]) {
            rotor.lower.constantsCm=constants.col(t.lower);
            rotor.band.upper.constantsCm=constants.col(t.upper);
            band=contour(m,lower,flip,t.wavenumberCm,temperatureK,rotor,cancel);
        } else {
            // The rigid shifts are shared by all bands of one symmetry.
            // Use the largest upward gap so no positive line is missed.
            auto& table=cache[lower][flip];
            if (table.empty()) table=contour(m,lower,flip,origin,temperatureK,rotor,cancel);
            band=table;
        }
        double sum=0.;
        auto dest=band.begin();
        for (auto line:band) {
            line.mode=int(k);
            if (!mixed && !averaged[k]) line.wavenumberCm=(line.wavenumberCm-origin)+t.wavenumberCm;
            const double nu=line.wavenumberCm;
            if (!(nu>0.)) continue;
            // As for the linear rotor, only relative component weights
            // need the true line frequency and stimulated-emission factor.
            line.weight*=nu*(kT>0. ? -std::expm1(-nu/kT) : 1.);
            sum+=line.weight;
            *dest++=line;
        }
        band.erase(dest,band.end());
        if (!(sum>0. && std::isfinite(sum)))
            throw std::domain_error("No positive-frequency lines in a populated water band.");
        // Coupling transfers intensity between bands. Use absolute
        // transition moments, without forcing a return to the J=0 area.
        const double area=mixed ? 2.*sum*s.levels[0].population/Spectral::wavenumberPerHartree : t.weight;
        if (!maxLowerJ && area<=budget) {
            // The whole hot band fits within the omission bound. Its
            // strongest component still carries the original band area.
            auto peak=*std::max_element(band.begin(),band.end(),
                [](const auto& a,const auto& b){return a.weight<b.weight;});
            peak.weight=area*scale;
            result.push_back(peak);
            continue;
        }
        if (!maxLowerJ) {
            // Spend at most an equal share of the total omitted-area
            // budget on each vibrational transition. Always keep its peak.
            std::sort(band.begin(),band.end(),[](const auto& a,const auto& b){return a.weight>b.weight;});
            double removed=0.;
            while (band.size()>1 && (removed+band.back().weight)/sum*area<=budget) {
                removed+=band.back().weight;
                band.pop_back();
            }
            sum=0.;
            for (const auto& line:band) sum+=line.weight;
        }
        for (auto& line:band) {
            line.weight=(line.weight/sum)*area*scale;
            if (line.weight>0.) result.push_back(line);
        }
    }
    return result;
}
}
