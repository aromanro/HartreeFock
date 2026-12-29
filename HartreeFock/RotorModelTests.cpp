#include "Vibrations.h"
#include "Constants.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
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
        const auto lines=spectrum(m,model,t,1.,3.);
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
        double ground=0.;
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
            if (!line.lowerJ) ground+=line.weight;
            else populations[line.lowerSublevel]+=line.weight;
        }
        require(ground>0. && std::abs(ground+populations.sum()-14.)<1.e-10,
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
            require(std::abs(parallel-4.)<1.e-12 && std::abs(perpendicular-1.)<1.e-12,
                "Coriolis correction changed the parallel or perpendicular integrated strength.");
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
    populatedRange();
    asymmetricTerms();
    coriolisTerms(HartreeFock::Rotor::Prolate);
    coriolisTerms(HartreeFock::Rotor::Oblate);
    rigidLimitAndValidation();
}
