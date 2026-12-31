#include "Vibrations.h"
#include "Constants.h"
#include <Eigen/LU>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    using Eigen::Matrix3d;
    using Eigen::Vector3d;

    void require(bool test, const char* message)
    {
        if (!test) throw std::runtime_error(message);
    }

    auto spectrum(const NormalModes& m, const RotorModel& model, double t, double even=1., double odd=1.)
    {
        return RotationalBands(m,t,nullptr,even,odd,IRIntensityUnit::Relative,model);
    }

    NormalModes linear()
    {
        // One parallel stretch and the two components of a degenerate bend.
        NormalModes m;
        m.rotor=Rotor::Linear;
        m.rotationalCm << 0.,5.,5.;
        m.frequenciesCm=Vector3d(1600.,700.,700.);
        m.modes=Eigen::MatrixXd::Zero(9,3);
        m.modes.topRows(3).setIdentity();
        m.dipoleDerivatives=Vector3d(2.,1.,1.).asDiagonal();
        m.intensities=Vector3d(4.,1.,1.);
        return m;
    }

    void linearTerms()
    {
        const auto m=linear();
        const double t=70., kT=t*BoltzmannHartreePerK*Spectral::wavenumberPerHartree;
        RotorModel model;
        model.maxLowerJ=4;
        model.lower.constantsCm=Vector3d(0.,4.,4.);
        model.lower.distortionCm=.015;
        model.band.upper.constantsCm=Vector3d(0.,3.8,3.8);
        model.band.upper.distortionCm=.008;
        model.band.doublingCm=.04;
        model.bands[0].upper.constantsCm=Vector3d(0.,3.7,3.7);
        model.bands[0].upper.distortionCm=.011;

        // Independent, normalized Hönl–London factors for a Sigma lower state.
        Eigen::VectorXd probability(5);
        for (int j=0;j<=4;++j) {
            const double x=j*(j+1.);
            probability[j]=(2*j+1)*(j%2 ? 3. : 1.)*std::exp(-(4.-.015*x)*x/kT);
        }
        probability/=probability.sum();
        const auto lines=RotationalBands(m,t,nullptr,1.,3.,IRIntensityUnit::Relative,model,
                                         LinearPolarization::Displacement,RotationalWeight::Angular);
        Vector3d total=Vector3d::Zero();
        bool seen[3][5][3]={};
        for (const auto& line : lines) {
            const int j=line.lowerJ, u=line.upperJ, d=u-j, k=line.mode;
            const bool bend=k!=0;
            require(k>=0 && k<3 && j>=0 && j<=4 && u>=0 && std::abs(d)<=1 && (bend ? u>=1 : d!=0) &&
                line.upperSublevel==int(bend) && line.exchangeParity==(j%2 ? -1 : 1),
                "Forbidden branch, lower J outside requested range or incorrect angular momentum.");
            require(!seen[k][j][d+1],"Duplicate parity components for a single branch.");
            seen[k][j][d+1]=true;
            const int parity=bend ? (d ? 1 : -1) : 0;
            const double x=j*(j+1.), y=u*(u+1.)-int(bend);
            const double lower=(4.-.015*x)*x;
            const double upper=bend ? (3.8-.008*y)*y-parity*.02*u*(u+1.) : (3.7-.011*y)*y;
            require(line.upperParity==parity &&
                std::abs(line.wavenumberCm-(m.frequenciesCm[k]+upper-lower))<1.e-10,
                "Incorrect effective linear terms, l doubling or P/Q/R parity.");
            const double g=2.*j+1.;
            const double fraction=bend ? (d==0 ? .5 : (d>0 ? j+2. : j-1.)/(2.*g))
                                       : (d>0 ? j+1. : j)/g;
            require(std::abs(line.weight-probability[j]*fraction*m.intensities[k])<1.e-12,
                "Incorrect distorted lower-state population or branch fraction.");
            total[k]+=line.weight;
        }
        require((total-m.intensities).norm()<1.e-11,"Lost integrated intensity in a linear band.");
        const auto sticks=InfraredLines(m,t,nullptr,IRIntensityUnit::KmPerMol,model);
        const auto equal=spectrum(m,model,t);
        require(sticks.size()==equal.size(),"InfraredLines ignored the requested effective rotor.");
        for (size_t i=0;i<sticks.size();++i)
            require(std::abs(sticks[i].energyHartree*Spectral::wavenumberPerHartree-equal[i].wavenumberCm)<1.e-10 &&
                std::abs(sticks[i].weight/IRKmPerMolFactor-equal[i].weight)<1.e-12,
                "Effective rotor line position or absolute intensity in InfraredLines.");

        // At T=0 an odd-only species starts at J=1 even with distortion.
        model.band.doublingCm=-.04;
        const auto odd=spectrum(m,model,0.,0.,1.);
        require(odd.size()==6,"Unexpected number of odd-only J=1 lines.");
        for (const auto& line : odd) {
            require(line.lowerJ==1,"Incorrect distorted lower state at zero temperature.");
            if (line.upperJ==1) require(std::abs(line.wavenumberCm-(700.+3.8-.008-.04-8.+.06))<1.e-10,
                "Changing the sign of q did not reverse the Q branch shift.");
        }
    }

    void absorptionWeights()
    {
        // Odd J only, through J=1. The stretch has P:R angular weights
        // 1:2, and each bend has Q:R weights 1:1. Low origins make
        // stimulated emission important even within one band.
        auto m=linear();
        m.frequenciesCm=Vector3d(15.,12.,12.);
        RotorModel model;
        model.maxLowerJ=1;
        for (const double kT : {0.,50.,1.e14}) {
            const double t=kT/(BoltzmannHartreePerK*Spectral::wavenumberPerHartree);
            const auto lines=spectrum(m,model,t,0.,1.);
            require(lines.size()==6,"Missing P, Q or R component in a single-J spectrum.");
            auto factor=[&](double nu) {
                if (!kT) return nu;
                // Independent small-argument limit for the hot test.
                return kT>1.e12 ? nu*nu/kT : nu*(1.-std::exp(-nu/kT));
            };
            for (const auto& line : lines) {
                const double left=line.mode ? factor(7.) : factor(5.);
                const double right=line.mode ? factor(27.) : 2.*factor(35.);
                const double expected=(line.upperJ==2 ? right : left)/(left+right);
                require(std::abs(line.weight/m.intensities[line.mode]-expected)<1.e-12,
                    "Incorrect frequency or stimulated-emission factor for a rotational branch.");
            }
        }
        m.frequenciesCm[0]=10.; // P(1) has zero frequency
        const auto lines=spectrum(m,model,0.,0.,1.);
        require(lines.size()==5,"Nonpositive rotational component retained.");
        for (const auto& line:lines) if (!line.mode)
            require(line.upperJ==2 && line.weight==m.intensities[0],
                "Remaining positive-frequency line lost its parent area.");
    }

    void diatomicResponse()
    {
        // A harmonic bond with mu(R) = mu0 + slope*(R-R0). The derivative
        // of B is -2B/R, so the signed fractional change in a transition
        // moment is -2B mu0 [J'(J'+1)-J(J+1)] / (R nu slope).
        const double r=2., nu=1800., mu0=.45, slope=.30;
        const Eigen::Vector2d masses(1.,19.);
        const double reduced=ElectronMassesPerU*masses.prod()/masses.sum();
        const double b=Spectral::wavenumberPerHartree/(2.*reduced*r*r);
        const double factor=-2.*b*mu0/(r*nu*slope);
        Systems::Molecule molecule;
        molecule.atoms.resize(2);
        molecule.atoms[0].position={1.,-1.,2.};
        molecule.atoms[1].position={1.+r,-1.,2.};
        Eigen::VectorXd dr(6);
        dr << -1.,0.,0.,1.,0.,0.;
        const auto x=CoordinatesBohr(molecule);
        auto m=AnalyzeVibrations(molecule,
            reduced*std::pow(nu/Spectral::wavenumberPerHartree,2)*dr*dr.transpose(),
            slope*Vector3d::UnitX()*dr.transpose(),masses);
        RotorModel model;
        model.maxLowerJ=1;
        const auto rigid=spectrum(m,model,0.,0.,1.);
        require(rigid.size()==2,"Expected P(1) and R(1) for the test bond.");
        m.hermanWallis=HarmonicHermanWallis(m,x,Vector3d::Zero());
        const auto zero=spectrum(m,model,0.,0.,1.);
        require(zero.size()==rigid.size(),"Zero permanent moment changed the bond line count.");
        for (size_t i=0;i<rigid.size();++i)
            require(std::abs(zero[i].weight/rigid[i].weight-1.)<1.e-12,
                "Zero permanent dipole changed a branch strength.");
        for (int phase=0;phase<2;++phase) {
            if (phase) {
                m.modes*=-1.;
                m.cartesianModes*=-1.;
                m.dipoleDerivatives*=-1.;
            }
            m.hermanWallis=HarmonicHermanWallis(m,x,mu0*Vector3d::UnitX());
            const auto corrected=spectrum(m,model,0.,0.,1.);
            require(corrected.size()==rigid.size(),"The bond response lost a P or R branch.");
            for (size_t i=0;i<rigid.size();++i) {
                const double change=rigid[i].upperJ ? 4. : -2.;
                require(corrected[i].wavenumberCm==rigid[i].wavenumberCm &&
                    std::abs(corrected[i].weight/rigid[i].weight-std::pow(1.+change*factor,2))<1.e-11,
                    "Incorrect centrifugal sign, amplitude, area normalization or mode phase.");
            }
        }

        // For a perpendicular band the upper centrifugal coordinate is
        // J'(J'+1)-1. Use unequal upper and lower responses to test both.
        auto bend=linear();
        const auto before=spectrum(bend,model,0.,0.,1.);
        bend.hermanWallis.resize(3);
        for (int k:{1,2}) {
            bend.hermanWallis[k].upper[k]=Vector3d(0.,.03,.03).asDiagonal();
            bend.hermanWallis[k].lower[k]=Vector3d(0.,-.01,-.01).asDiagonal();
        }
        const auto after=spectrum(bend,model,0.,0.,1.);
        require(after.size()==before.size(),"Unexpected centrifugal bend lines.");
        for (size_t i=0;i<before.size();++i) {
            const int j=before[i].upperJ;
            const double a=before[i].mode ? 1.+.03*(j*(j+1.)-1.)-.02 : 1.;
            require(std::abs(after[i].weight/before[i].weight-a*a)<1.e-12,
                "Perpendicular response lost the vibrational angular momentum.");
        }
    }

    void inertiaResponse()
    {
        // Differentiate the inverse of the actual displaced inertia, using
        // fixed equilibrium axes. Rediagonalizing it would erase cross terms.
        Systems::Molecule molecule;
        molecule.atoms.resize(3);
        molecule.atoms[0].position={1.,-1.,0.};
        molecule.atoms[1].position={2.,1.,.5};
        molecule.atoms[2].position={-1.,.5,1.};
        const auto x=CoordinatesBohr(molecule);
        const auto m=AnalyzeVibrations(molecule,Eigen::MatrixXd::Identity(9,9),
            Eigen::MatrixXd::Identity(3,9),Vector3d(1.,12.,16.));
        const Vector3d mu(.3,-.6,.7);
        const auto hw=HarmonicHermanWallis(m,x,mu);
        require(m.rotor==Rotor::Asymmetric && hw.size()==3,"Missing asymmetric-top responses.");
        const Vector3d body=m.axes.transpose()*mu;
        for (int k=0;k<3;++k) {
            auto constants=[&](double q) -> Matrix3d {
                Matrix3d inertia=Matrix3d::Zero();
                for (int i=0;i<3;++i) {
                    const Vector3d r=m.axes.transpose()*(x.segment<3>(3*i)-m.centerBohr+
                        q*m.cartesianModes.col(k).segment<3>(3*i));
                    inertia+=ElectronMassesPerU*m.massesU[i]*(r.squaredNorm()*Matrix3d::Identity()-r*r.transpose());
                }
                return .5*Spectral::wavenumberPerHartree*inertia.inverse();
            };
            const double h=.001;
            const Matrix3d derivative=(constants(h)-constants(-h))/(2.*h*m.frequenciesCm[k]);
            for (int a=0;a<3;++a)
                require(hw[k].upper[a].isApprox(body[a]*derivative,1.e-7) &&
                        hw[k].lower[a].isApprox(-body[a]*derivative,1.e-7),
                    "Harmonic centrifugal tensor disagrees with displaced inverse inertia.");
        }
    }

    void topResponse()
    {
        NormalModes m;
        m.rotor=Rotor::Asymmetric;
        m.rotationalCm << 28.,15.,9.;
        m.frequenciesCm=Eigen::VectorXd::Constant(1,1200.);
        m.dipoleDerivatives=Vector3d(1.,2.,0.);
        m.intensities=Eigen::VectorXd::Constant(1,5.);
        m.hermanWallis.resize(1);
        auto& hw=m.hermanWallis[0];
        // At J=0 -> 1 the three final states transform like Cartesian
        // vectors. J.G.J = tr(G)I-G on those vectors. In particular a,c
        // and b,c cross terms lend intensity to the dark c component.
        hw.upper[0] << .01,.02,.05, .02,.03,0., .05,0.,.04;
        hw.upper[1] << .02,.03,0., .03,.01,-.12, 0.,-.12,.04;
        hw.lower[2]=.04*Matrix3d::Identity(); // vanishes at J=0
        const Vector3d effective(1.+.03+.04-.03,2.+.02+.04-.02,-.05+.12);
        const Vector3d nu(1224.,1237.,1243.);
        const double baseline=nu[0]+4.*nu[1];
        RotorModel model;
        for (int axis:{-1,1,2}) {
            m.exchangeAxis=axis;
            const auto lines=spectrum(m,model,0.);
            require(lines.size()==3,"A top cross term failed to activate a missing dipole component.");
            for (const auto& line:lines) {
                const int a=line.upperSublevel;
                require(a>=0 && a<3 && std::abs(line.wavenumberCm-nu[a])<1.e-10 &&
                    std::abs(line.weight-5.*nu[a]*effective[a]*effective[a]/baseline)<1.e-11,
                    "Incorrect signed top tensor, cyclic axis choice or area normalization.");
            }
        }
        // An isotropic quadratic operator is a scalar on each J shell,
        // even with different initial and final asymmetric-top eigenbases.
        m.exchangeAxis=1;
        m.dipoleDerivatives=Vector3d(1.,2.,-3.);
        m.intensities[0]=14.;
        m.hermanWallis.clear();
        model.band.upper.constantsCm=Vector3d(27.,14.,8.);
        model.maxLowerJ=2;
        const auto plain=spectrum(m,model,120.,1.,3.);
        m.hermanWallis.resize(1);
        for (int i=0;i<3;++i) {
            m.hermanWallis[0].upper[i]=.01*m.dipoleDerivatives(i,0)*Matrix3d::Identity();
            m.hermanWallis[0].lower[i]=-.02*m.dipoleDerivatives(i,0)*Matrix3d::Identity();
        }
        const auto lines=spectrum(m,model,120.,1.,3.);
        require(!lines.empty() && lines.size()==plain.size(),"Isotropic response changed the allowed top lines.");
        for (size_t i=0;i<lines.size();++i) {
            const int l=lines[i].lowerJ,u=lines[i].upperJ;
            const double factor=1.+.01*u*(u+1)-.02*l*(l+1);
            require(lines[i].wavenumberCm==plain[i].wavenumberCm &&
                std::abs(lines[i].weight-plain[i].weight*factor*factor)<1.e-11,
                "Isotropic top response did not follow both rotational quantum numbers.");
        }
        auto rejects=[&](RotationalWeight weighting) {
            try {
                RotationalBands(m,120.,nullptr,1.,1.,IRIntensityUnit::Relative,model,
                    LinearPolarization::Displacement,weighting);
            } catch (const std::invalid_argument&) { return; }
            throw std::runtime_error("Invalid rotational intensity response accepted.");
        };
        rejects(RotationalWeight::Angular);
        m.hermanWallis.emplace_back();
        rejects(RotationalWeight::Absorption);
        m.hermanWallis.pop_back();
        m.hermanWallis[0].upper[0](1,2)=.1;
        rejects(RotationalWeight::Absorption);
        m.hermanWallis[0].upper[0](1,2)=0.;
        m.hermanWallis[0].lower[1](0,0)=std::numeric_limits<double>::quiet_NaN();
        rejects(RotationalWeight::Absorption);
    }

    void populatedRange()
    {
        const auto m=linear();
        RotorModel model;
        model.maxLowerJ=1;
        // The upper D expansion turns over between J'=1 and 2. At T=0
        // or with odd J excluded only the J=0 -> 1 lines are needed.
        model.band.upper.distortionCm=.5;
        const double t=1./(BoltzmannHartreePerK*Spectral::wavenumberPerHartree);
        const auto cold=spectrum(m,model,0.);
        const auto even=spectrum(m,model,t,1.,0.);
        model.maxLowerJ.reset();
        const auto automatic=spectrum(m,model,t,1.,0.);
        for (const auto* band:{&cold,&even,&automatic}) {
            require(band->size()==3,"Unpopulated lower shell affected the effective rotor.");
            for (const auto& line:*band)
                require(!line.lowerJ && line.upperJ==1 && line.weight==m.intensities[line.mode],
                    "Unexpected spin-forbidden line or incorrect J=0 strength.");
        }

        // For a bend J'=2 has X=5. B - 2 D X stays positive even
        // though using the parallel X=6 would signal turnover.
        model.maxLowerJ=1;
        model.band.upper.distortionCm=.45;
        model.bands[0].upper.distortionCm=0.;
        const auto odd=spectrum(m,model,0.,0.,1.);
        int bends=0;
        for (const auto& line:odd) if (line.mode && line.upperJ==2) {
            ++bends;
            require(std::abs(line.wavenumberCm-(700.+5.*5.-.45*25.-10.))<1.e-10,
                "Incorrect effective upper term for a bend near turnover.");
        }
        require(bends==2,"Lost a valid R(1) linear bend branch.");

        // The spin factor cancels in a one-shell partition even for a
        // very weak line. A product formed before normalization underflows.
        auto weak=m;
        weak.dipoleDerivatives*=1.e-14;
        weak.intensities*=1.e-28;
        const auto faint=spectrum(weak,{},.001,1.e-300,1.);
        require(faint.size()==3,"Lost weak lines at low temperature and unequal spin weights.");
        for (const auto& line:faint)
            require(std::abs(line.weight/weak.intensities[line.mode]-1.)<1.e-12,
                "Incorrect low-temperature partition for a weak line.");
    }

    void asymmetricTerms()
    {
        NormalModes m;
        m.rotor=Rotor::Asymmetric;
        m.rotationalCm << 28.,15.,9.;
        m.exchangeAxis=1;
        m.frequenciesCm=Eigen::VectorXd::Constant(1,1500.);
        m.dipoleDerivatives=Vector3d(1.,2.,3.);
        m.intensities=Eigen::VectorXd::Constant(1,14.);
        RotorModel model;
        model.lower.constantsCm=Vector3d(25.,14.,8.);
        model.lower.distortionCm=.02;
        model.band.upper.constantsCm=Vector3d(23.,12.,7.);
        model.band.upper.distortionCm=.01;
        model.maxLowerJ=1;

        // J=1 eigenvalues are sums of pairs of principal constants. At J=2
        // the two mixed K=0,2 energies involve the asymmetry discriminant.
        const Vector3d lower(22.,33.,39.), upper(19.,30.,35.);
        const double split=2.*std::sqrt(23.*23.+12.*12.+7.*7.-23.*12.-12.*7.-23.*7.);
        std::array<double,5> second{84.-split,63.,78.,111.,84.+split};
        std::sort(second.begin(),second.end());
        const double t=65., kT=t*BoltzmannHartreePerK*Spectral::wavenumberPerHartree;
        double ground=0., total=0.;
        Vector3d populations=Vector3d::Zero();
        for (const auto& line : spectrum(m,model,t,1.,3.)) {
            require(line.lowerJ>=0 && line.lowerJ<=1 && line.upperJ>=0 && line.upperJ<=2 &&
                line.lowerSublevel>=0 && line.lowerSublevel<=2*line.lowerJ &&
                line.upperSublevel>=0 && line.upperSublevel<=2*line.upperJ,
                "Effective asymmetric top sublevel indices outside the requested range.");
            const double a=line.lowerJ ? lower[line.lowerSublevel]-.08 : 0.;
            const double b=line.upperJ==2 ? second[line.upperSublevel]-.36 :
                           line.upperJ==1 ? upper[line.upperSublevel]-.04 : 0.;
            require(std::abs(line.wavenumberCm-(1500.+b-a))<1.e-10,
                "Incorrect upper or lower effective asymmetric top energies.");
            total+=line.weight;
            const double nu=1500.+b-a;
            const double angular=line.weight/(nu*(-std::expm1(-nu/kT)));
            if (!line.lowerJ) ground+=angular;
            else populations[line.lowerSublevel]+=angular;
        }
        require(ground>0. && std::abs(total-14.)<1.e-10,
            "Asymmetric top lost intensity with distinct rotational constants.");
        for (int i=0;i<3;++i)
            require(std::abs(populations[i]/ground-3.*(i==1 ? 1. : 3.)*std::exp(-((lower[i]-.08)/kT)))<1.e-10,
                "Asymmetric top used upper energies or omitted lower exchange multiplicity.");
    }

    void coriolisTerms(Rotor rotor)
    {
        const bool prolate=rotor==Rotor::Prolate;
        const int axis=prolate ? 0 : 2;
        NormalModes m;
        m.rotor=rotor;
        m.rotationalCm=prolate ? Vector3d(20.,10.,10.) : Vector3d(10.,10.,6.);
        m.frequenciesCm=Eigen::VectorXd::Constant(1,1200.);
        m.dipoleDerivatives=2.*Vector3d::Unit(axis)+Vector3d::Unit(1);
        m.intensities=Eigen::VectorXd::Constant(1,5.);
        RotorModel model;
        model.band.upper.constantsCm=prolate ? Vector3d(18.,9.,9.) : Vector3d(9.,9.,5.);
        const double axial=(*model.band.upper.constantsCm)[axis];
        for (double zeta : {-.15,.15}) {
            model.band.zeta=zeta;
            double parallel=0., perpendicular=0.;
            for (const auto& l : spectrum(m,model,0.)) {
                require(!l.lowerJ && l.upperJ==1,"Forbidden cold symmetric top transition.");
                if (std::abs(l.wavenumberCm-1218.)<1.e-10) parallel+=l.weight;
                else {
                    require(std::abs(l.wavenumberCm-(1209.+axial*(1.-2.*zeta)))<1.e-10,
                        "Incorrect Coriolis sign or symmetry axis for the perpendicular band.");
                    perpendicular+=l.weight;
                }
            }
            const double ratio=4.*1218./(1209.+axial*(1.-2.*zeta));
            require(std::abs(parallel+perpendicular-5.)<1.e-12 && std::abs(parallel/perpendicular-ratio)<1.e-12,
                "Incorrect frequency weighting of the cold Coriolis components.");
        }

        model.maxLowerJ=1;
        double total=0.;
        bool positive=false, negative=false;
        for (const auto& l : spectrum(m,model,50.)) {
            const int k=l.lowerK, u=l.upperK, delta=u-k;
            require(std::abs(k)<=l.lowerJ && std::abs(u)<=l.upperJ && std::abs(delta)<=1,
                "Invalid signed K labels for a symmetric top.");
            const double lower=10.*l.lowerJ*(l.lowerJ+1.)+(m.rotationalCm[axis]-10.)*k*k;
            const double upper=9.*l.upperJ*(l.upperJ+1.)+(axial-9.)*u*u-2.*axial*u*delta*model.band.zeta;
            require(std::abs(l.wavenumberCm-(1200.+upper-lower))<1.e-10,
                "Incorrect effective terms for a thermally excited symmetric top.");
            positive|=u==2;
            negative|=u==-2;
            total+=l.weight;
        }
        require(positive && negative && std::abs(total-5.)<1.e-11,
            "Lost a signed K branch or incorrect symmetric-top partition sum.");
    }

    void rigidLimitAndValidation()
    {
        const auto m=linear();
        RotorModel model;
        model.lower.constantsCm=model.band.upper.constantsCm=m.rotationalCm;
        const auto reference=RotationalBands(m,50.);
        const auto lines=spectrum(m,model,50.);
        require(lines.size()==reference.size(),"Explicit rigid constants changed the line count.");
        for (size_t i=0;i<lines.size();++i)
            require(std::abs(lines[i].weight-reference[i].weight)<1.e-12 &&
                std::abs(lines[i].wavenumberCm-reference[i].wavenumberCm)<1.e-10,
                "Vanishing corrections failed to recover rigid line positions and intensities.");
        auto rejects=[&](RotorModel invalid,double even=1.) {
            try { spectrum(m,invalid,50.,even); }
            catch (const std::invalid_argument&) { return; }
            catch (const std::length_error&) { return; }
            throw std::runtime_error("Invalid effective rotor parameters accepted.");
        };
        model.maxLowerJ=0;
        rejects(model,0.);
        model.maxLowerJ=-1;
        rejects(model);
        model.maxLowerJ=3;
        model.band.zeta=.2;
        rejects(model);
        model.band.zeta=0.;
        model.bands[3].upper.distortionCm=.001;
        rejects(model);
        model.bands.clear();
        model.lower.distortionCm=-.01;
        rejects(model);
        model.lower.distortionCm=0.;
        model.band.doublingCm=std::numeric_limits<double>::quiet_NaN();
        rejects(model);
        model.band.doublingCm=0.;
        model.band.upper.distortionCm=.13; // upper J=4 lies past turnover
        rejects(model);
        model.band.upper.distortionCm=0.;
        model.lower.distortionCm=.21; // lower J=3 lies past turnover
        rejects(model);
        model.lower.distortionCm=0.;
        model.band.upper.constantsCm=Vector3d(0.,0.,0.);
        rejects(model);
    }
}

void runRotorModelTests()
{
    linearTerms();
    absorptionWeights();
    diatomicResponse();
    inertiaResponse();
    topResponse();
    populatedRange();
    asymmetricTerms();
    coriolisTerms(HartreeFock::Rotor::Prolate);
    coriolisTerms(HartreeFock::Rotor::Oblate);
    rigidLimitAndValidation();
}
