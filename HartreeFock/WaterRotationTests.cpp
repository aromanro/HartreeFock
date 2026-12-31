#include "WaterRotation.h"
#include "CoupledRotation.h"
#include "Constants.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    using Eigen::Vector3d;

    void require(bool test,const char* message) {
        if (!test) throw std::runtime_error(message);
    }

    // Translated, rotated H-O-H. Three independent bond springs provide
    // positive normal modes without a reference spectrum or an SCF solve.
    struct Example {
        Systems::Molecule molecule;
        NormalModes modes;
        AnharmonicField field;
        int odd=-1;

        Example() {
            const Vector3d x(.8,.48,-.36),y(0.,.6,.8),origin(2.,-3.,1.);
            molecule.alphaElectrons=molecule.betaElectrons=5;
            for (int i=0;i<3;++i) {
                molecule.atoms.emplace_back(i==1 ? 8 : 1);
                const Vector3d r=origin+(i-1)*1.45*x+(i==1 ? 0. : 1.1)*y;
                molecule.atoms.back().SetPosition({r.x(),r.y(),r.z()});
            }
            Eigen::MatrixXd h=Eigen::MatrixXd::Zero(9,9);
            for (int i=0;i<3;++i) {
                Eigen::VectorXd g=Eigen::VectorXd::Zero(9);
                const Vector3d v=((i-1)*1.45*x+(i==1 ? 0. : 1.1)*y).normalized();
                if (i==1) {
                    g.head<3>()=x;
                    g.tail<3>()=-x;
                } else {
                    g.segment<3>(3*i)=v;
                    g.segment<3>(3)=-v;
                }
                h.noalias()+=(i==1 ? .07 : .5)*g*g.transpose();
            }
            modes=AnalyzeVibrations(molecule,h);
            require(modes.exchangeAxis==1,"Missing H2O exchange axis.");
            // Deliberately permute the force-field modes. Only the odd
            // mode displaces O parallel to the H-H separation vector.
            field.modes={2,0,1};
            field.frequenciesCm.resize(3);
            field.cubicCm.setZero(3,9);
            field.quarticCm.setZero(9,9);
            field.dipole1.resize(3,3);
            field.dipole2.setZero(3,9);
            field.dipole3.setZero(3,27);
            for (int i=0;i<3;++i) {
                const int k=field.modes[i];
                field.frequenciesCm[i]=modes.frequenciesCm[k];
                if (std::abs(x.dot(modes.modes.col(k).segment<3>(3)))>1.e-6) odd=i;
                field.dipole1.col(i)=odd==i ? x : y;
            }
            require(odd>=0,"Missing antisymmetric mode in synthetic H2O.");
        }
    };

    // For ordinary water the J_Ka,Kc level has C2(b) parity (-1)^(Ka+Kc).
    int exchange(int j,int sublevel) {
        const int ka=(sublevel+1)/2,kc=j-sublevel/2;
        return (ka+kc)%2 ? -1 : 1;
    }

    int index(int j,int ka,int kc) {
        return j*j+j+ka-kc;
    }

    const RotorJump& jump(const RotorLevel& source,int target) {
        for (const auto& t:source.jumps)
            if (index(t.J,t.Ka,t.Kc)==target) return t;
        throw std::runtime_error("Missing water rotor dipole transition.");
    }

    void checkLadder() {
        const Vector3d abc(27.,14.,9.);
        constexpr int last=24;
        const auto a=WaterDipoleLadder(abc,0,last);
        const auto b=WaterDipoleLadder(abc,1,last);
        require(a.size()==(last+1)*(last+1) && a.size()==b.size() &&
            a.front().jumps.size()==1 && b.front().jumps.size()==1 &&
            std::abs(jump(a.front(),1).gapCm-23.)<1.e-12 &&
            std::abs(jump(b.front(),2).gapCm-36.)<1.e-12,
            "Incorrect water rotor ground-state branches.");
        // A closed path 000 -> 111 -> 110 -> 101 -> 000 checks the
        // relative a/b phases independently of any eigenvector sign.
        const double loop=jump(b[0],2).amplitude*jump(a[2],3).amplitude*
                          jump(b[3],1).amplitude*jump(a[1],0).amplitude;
        require(std::abs(loop+.5/std::sqrt(3.))<1.e-12,"Inconsistent water dipole phases.");
        for (int axis:{0,1}) {
            const auto& ladder=axis ? b : a;
            bool beyond=false;
            std::vector<int> visited((last+2)*(last+2),-1);
            for (int i=0;i<int(ladder.size());++i) {
                const auto& l=ladder[i];
                require(index(l.J,l.Ka,l.Kc)==i && l.energyCm==a[i].energyCm &&
                    l.exchangeParity==((l.Ka+axis*l.Kc)%2 ? -1 : 1),
                    "Incorrect water rotor index, energy or exchange parity.");
                double norm=0.;
                for (const auto& t:l.jumps) {
                    const int target=index(t.J,t.Ka,t.Kc);
                    require(t.J>=0 && t.J<=last+1 && std::abs(l.J-t.J)<=1 &&
                        t.Ka>=0 && t.Ka<=t.J && t.Kc>=0 && t.Kc<=t.J &&
                        ((l.Kc+t.Kc)%2)==1 && ((l.Ka+t.Ka)%2)==axis &&
                        t.probability>0. && t.probability==t.amplitude*t.amplitude &&
                        visited[target]!=i,"Invalid water dipole jump.");
                    visited[target]=i;
                    norm+=t.probability;
                    if (t.J>last) { beyond=true; continue; }
                    const auto& other=ladder[target];
                    const auto& reverse=jump(other,i);
                    const double phase=(axis ? 1. : -1.)*(l.J==t.J ? 1. : -1.);
                    require(t.gapCm==other.energyCm-l.energyCm && t.gapCm==-reverse.gapCm &&
                        other.exchangeParity==l.exchangeParity &&
                        std::abs(std::sqrt(2.*l.J+1.)*t.amplitude-
                            phase*std::sqrt(2.*t.J+1.)*reverse.amplitude)<1.e-12,
                        "Water dipole reciprocity or exchange symmetry failed.");
                }
                require(std::abs(norm-1.)<1.e-12,"Water dipole probabilities lost normalization.");
            }
            require(beyond,"Water ladder omitted targets above the last source J.");

            // Compare against a separately normalized vibrational contour
            // in the same b,c,a frame, including unresolved high-J pairs.
            NormalModes m;
            m.rotor=Rotor::Asymmetric;
            m.exchangeAxis=1;
            m.rotationalCm=abc;
            m.frequenciesCm=Eigen::VectorXd::Constant(1,50000.);
            m.intensities=Eigen::VectorXd::Ones(1);
            m.dipoleDerivatives=m.axes.col(axis);
            RotorModel model;
            model.maxLowerJ=last;
            const auto optical=RotationalBands(m,296.,nullptr,1.,1.,IRIntensityUnit::Relative,model);
            for (const auto& line:optical) {
                const int source=line.lowerJ*line.lowerJ+line.lowerSublevel;
                const int target=line.upperJ*line.upperJ+line.upperSublevel;
                const auto& t=jump(ladder[source],target);
                require(line.exchangeParity==b[source].exchangeParity &&
                    std::abs(line.wavenumberCm-50000.-t.gapCm)<1.e-9,
                    "Water dipole labels disagree with the optical rotor.");
            }
        }
        require(WaterDipoleLadder(abc,1,0)[0].jumps.size()==1,"Missing upper J=1 dipole target.");
        std::atomic_bool stop{true};
        try { WaterDipoleLadder(abc,1,4,&stop); }
        catch (const std::runtime_error&) { return; }
        throw std::runtime_error("Water dipole ladder ignored cancellation.");
    }

    void checkRecoupling() {
        // Independent reductions of the magnetic sums for Q and R/P
        // branches. The optical J=0 -> 0 tensor is identically zero.
        require(DipoleRecoupling(0,0,0)==0. && DipoleRecoupling(0,0,1)==0.,
            "Nonzero forbidden dipole recoupling.");
        for (int j=0;j<=96;++j) {
            const double same=std::sqrt(j*(j+2.))/(j+1.);
            const double adjacent=std::pow((2.*j+1.)*(2.*j+5.)/std::pow(2.*j+3.,2),.25);
            for (int step:{0,1}) {
                const double r=step ? adjacent : same;
                require(std::abs(DipoleRecoupling(j,j+1,step)-r)<1.e-12 &&
                    std::abs(DipoleRecoupling(j+1,j,step)-r)<1.e-12,
                    "Incorrect P/R branch dipole recoupling.");
                if (j) require(std::abs(DipoleRecoupling(j,j,step)-
                    (step ? same : 1.-1./(j*(j+1.))))<1.e-12,
                    "Incorrect Q branch dipole recoupling.");
            }
        }
    }

    void checkAverages(Example e) {
        // Choose one symmetric mode to be a uniform dilation about the
        // mass center. Every principal moment then scales by (1+a*q)^2.
        // The inverse through second order is 1-2*a*q+3*a^2*q^2. The
        // other two modes cancel in the level differences below.
        auto& m=e.modes;
        const auto& f=e.field;
        const int even=(e.odd+1)%3,k=f.modes[even],other=f.modes[(even+1)%3];
        const auto x=CoordinatesBohr(e.molecule);
        Eigen::VectorXd radial=x;
        for (int i=0;i<3;++i)
            radial.segment<3>(3*i)=std::sqrt(m.massesU[i]*ElectronMassesPerU)*
                (x.segment<3>(3*i)-m.centerBohr);
        const double a=std::sqrt(Spectral::wavenumberPerHartree/f.frequenciesCm[even])/radial.norm();
        m.modes.col(k)=radial.normalized();
        m.modes.col(other)-=m.modes.col(k).dot(m.modes.col(other))*m.modes.col(k);
        m.modes.col(other).normalize();
        AnharmonicSpectrum s;
        s.basis.setZero(2,3);
        s.basis(1,even)=1;
        s.coefficients.setIdentity(2,2);
        s.levels.resize(2);
        // The one-quantum product is at the basis boundary. Projecting
        // q back onto the truncated basis before squaring would fail.
        auto abc=WaterRotationalConstants(m,f,s,x);
        require((abc.col(1)-abc.col(0)).isApprox(3.*a*a*m.rotationalCm,1.e-10),
            "Missing quadratic inverse inertia or basis-boundary contribution.");
        s.coefficients<<1.,1.,1.,-1.;
        s.coefficients*=std::sqrt(.5);
        abc=WaterRotationalConstants(m,f,s,x);
        require((abc.col(1)-abc.col(0)).isApprox(2.*std::sqrt(2.)*a*m.rotationalCm,1.e-10),
            "Incorrect VCI mean displacement contribution to the inertia.");
        m.modes.col(k)*=-1.;
        s.coefficients.row(1)*=-1.;
        m.axes.col(1)*=-1.;
        Eigen::VectorXd shifted=x;
        for (int i=0;i<3;++i) shifted.segment<3>(3*i)+=Vector3d(-4.,2.,1.);
        require(abc.isApprox(WaterRotationalConstants(m,f,s,shifted),1.e-12),
            "Rotational constants depend on origin or normal-mode phase.");
        shifted[0]+=.01;
        try { WaterRotationalConstants(m,f,s,shifted); }
        catch (const std::invalid_argument&) { return; }
        throw std::runtime_error("Mismatched geometry used to average water inertia.");
    }

    void checkCoupling(const Example& e) {
        auto f=e.field;
        auto m=e.modes;
        const auto x=CoordinatesBohr(e.molecule);
        SetVibrationalAngularMomentum(f,m);
        AnharmonicOptions o;
        o.method=AnharmonicMethod::VCI;
        o.basisQuanta=4;
        const auto s=AnharmonicInfrared(f,o,294.);
        WaterCoupling opt;
        opt.permanentDipole=Vector3d(0.,.42,.56);
        opt.jobs=1;
        require(opt.states==40 && opt.lowerJLimit(1000.,m)>opt.lowerJLimit(294.,m) &&
            opt.lowerJLimit(1000.,m)>=20 && opt.lowerJLimit(0.,m)==0,
            "Water coupling default or thermal coverage changed.");
        auto run=[&]() {return WaterRovibrationalBands(m,f,s,294.,nullptr,IRIntensityUnit::KmPerMol,5,x,opt);};
        const auto lines=run();
        require(!lines.empty(),"Missing coupled H2O lines.");
        // A left-handed eigensystem must give the same physical sign
        // for the Jc*pi_c cross term. Change scheduling at the same time.
        m.axes.col(2)*=-1.;
        SetVibrationalAngularMomentum(f,m);
        opt.jobs=2;
        const auto reversed=run();
        require(lines.size()==reversed.size(),"H2O spectrum depends on handedness.");
        double mixed=0.;
        for (size_t i=0;i<lines.size();++i) {
            const auto& a=lines[i];
            const auto& b=reversed[i];
            require(a.mode==b.mode && a.lowerJ==b.lowerJ && a.upperJ==b.upperJ &&
                a.lowerSublevel==b.lowerSublevel && a.upperSublevel==b.upperSublevel &&
                a.parentPhase==b.parentPhase && std::abs(a.weight-b.weight)<1.e-10 &&
                std::abs(a.wavenumberCm-b.wavenumberCm)<1.e-9,
                "H2O axis reversal or worker count changed a component.");
            const auto& t=s.lines[a.mode];
            if (t.lower || t.upper>4) continue;
            const bool flip=s.levels[t.upper].quanta[e.odd]%2!=0;
            require(a.lowerJ<=5 && std::abs(a.lowerJ-a.upperJ)<=1 &&
                a.exchangeParity==exchange(a.lowerJ,a.lowerSublevel) &&
                a.exchangeParity*exchange(a.upperJ,a.upperSublevel)==(flip ? -1 : 1) &&
                (a.lowerJ+a.upperJ+a.lowerSublevel/2+a.upperSublevel/2)%2,
                "Coupled H2O component violates angular or permutation symmetry.");
            if (t.upper==1 && a.wavenumberCm<t.wavenumberCm) mixed+=a.weight;
        }
        opt.permanentDipole.setZero();
        double control=0.;
        for (const auto& a:run()) {
            const auto& t=s.lines[a.mode];
            if (!t.lower && t.upper==1 && a.wavenumberCm<t.wavenumberCm) control+=a.weight;
        }
        require(mixed>0. && std::abs(mixed-control)>1.e-5,
            "Ground-state dipole did not contribute to rotational intensity borrowing.");

        // Shrink the switch to lower J=2. The last coupled R(2) needs
        // J'=3, but the P/Q/R branches from J=3 and above must all
        // use independent rotors. The permanent dipole cannot contribute
        // to an independent vibrational transition, even at the boundary.
        opt.maxJ=2;
        using Key=std::array<int,5>;
        auto tail=[&]() {
            std::map<Key,RotationalLine> result;
            for (const auto& a:run()) {
                const auto& t=s.lines[a.mode];
                if (!t.lower && t.upper<=4 && a.lowerJ>opt.maxJ)
                    result.emplace(Key{a.mode,a.lowerJ,a.upperJ,a.lowerSublevel,a.upperSublevel},a);
            }
            return result;
        };
        const auto zero=tail();
        opt.permanentDipole=Vector3d(0.,.42,.56);
        const auto withDipole=tail();
        require(zero.size()==withDipole.size(),"Spurious coupled lines in the water rotor tail.");
        bool p=false,r=false;
        for (const auto& [key,a]:withDipole) {
            const auto& b=zero.at(key);
            require(a.parentPhase==b.parentPhase && std::abs(a.weight-b.weight)<1.e-11 &&
                std::abs(a.wavenumberCm-b.wavenumberCm)<1.e-10,
                "A water line crosses between coupled and independent rotor bases.");
            p|=a.lowerJ==4 && a.upperJ==3;
            r|=a.lowerJ==3 && a.upperJ==4;
        }
        require(p && r,"Missing water transitions across the former coupling boundary.");
        // With no change to the diagonal model, moving the cutoff must
        // leave all independent frequencies intact. The global rotational
        // partition may change, but relative populations must agree.
        opt.maxJ=0;
        const auto reference=tail();
        double sum=0.,refSum=0.;
        for (const auto& [key,a]:withDipole) {
            const auto& b=reference.at(key);
            require(std::abs(a.wavenumberCm-b.wavenumberCm)<1.e-10,
                "Coupled energy used for an independent water transition.");
            sum+=a.weight;
            refSum+=b.weight;
        }
        for (const auto& [key,a]:withDipole)
            require(std::abs(a.weight/sum-reference.at(key).weight/refSum)<1.e-11,
                "Mixed water rotor populations across the coupling boundary.");
        opt.inertiaOrder=3;
        try {run();}
        catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Invalid H2O inertia expansion order accepted.");
    }

    void generalRotation(const Example& e) {
        // With only ground-state populations the general calculation and
        // water's specialized four-block implementation must agree in
        // absolute units on the low bands, line by line.
        const auto x=CoordinatesBohr(e.molecule);
        auto f=e.field;
        SetVibrationalAngularMomentum(f,e.modes);
        AnharmonicOptions o;
        o.method=AnharmonicMethod::VCI;
        o.populatedQuanta=0;
        const auto s=AnharmonicInfrared(f,o,294.);
        CoupledRotation c;
        WaterCoupling w;
        c.permanentDipole=w.permanentDipole=Vector3d(0.,.42,.56);
        const auto a=WaterRovibrationalBands(e.modes,f,s,294.,nullptr,IRIntensityUnit::KmPerMol,3,x,w);
        const auto b=CoupledTopBands(e.modes,f,s,x,294.,c,nullptr,1.,3.,IRIntensityUnit::KmPerMol,3);
        auto strongest=[&](const std::vector<RotationalLine>& lines) {
            std::map<std::array<int,5>,RotationalLine> table;
            for (const auto& t:lines) if (s.lines[t.mode].upper<=4 && t.weight>1.e-8)
                table.emplace(std::array{t.mode,t.lowerJ,t.upperJ,t.lowerSublevel,t.upperSublevel},t);
            return table;
        };
        const auto first=strongest(a),second=strongest(b);
        require(first.size()==second.size() && first.size()>20,"Coupled water parent labels changed.");
        for (const auto& [key,t]:first) {
            const auto& u=second.at(key);
            require(std::abs(t.wavenumberCm-u.wavenumberCm)<1.e-8 &&
                std::abs(t.weight-u.weight)<1.e-8*(1.+t.weight) && t.exchangeParity==u.exchangeParity &&
                t.parentPhase==u.parentPhase,"General and specialized water solvers disagree.");
        }
    }

    void nonplanarRotation() {
        // Four distinguishable atoms with six unequal bond springs.
        // No planar restriction, exchange symmetry or zero principal
        // dipole component can be assumed by the solver.
        Systems::Molecule molecule;
        const std::array<Vector3d,4> r{Vector3d(0.,0.,0.),Vector3d(1.7,.1,0.),
            Vector3d(-.4,2.,.2),Vector3d(.1,-.3,1.8)};
        Eigen::MatrixXd h=Eigen::MatrixXd::Zero(12,12);
        for (int i=0;i<4;++i) {
            molecule.atoms.emplace_back(std::array{7,1,6,8}[i]);
            molecule.atoms.back().SetPosition({r[i].x(),r[i].y(),r[i].z()});
            for (int k=0;k<i;++k) {
                Eigen::VectorXd g=Eigen::VectorXd::Zero(12);
                g.segment<3>(3*i)=(r[i]-r[k]).normalized();
                g.segment<3>(3*k)=-g.segment<3>(3*i);
                h.noalias()+=((i+2*k+1)*.063)*g*g.transpose();
            }
        }
        auto m=AnalyzeVibrations(molecule,h);
        require(m.exchangeAxis<0 && m.modes.cols()==6,"Bad asymmetric rotor fixture.");
        const auto x=CoordinatesBohr(molecule);
        AnharmonicField f;
        f.frequenciesCm=m.frequenciesCm;
        f.cubicCm.setZero(6,36);
        f.quarticCm.setZero(36,36);
        f.dipole1.resize(3,6);
        for (int k=0;k<6;++k) f.dipole1.col(k)=.01*Vector3d(1.+k,1.-k,.1*k*k);
        f.dipole2.setZero(3,36);
        f.dipole3.setZero(3,216);
        SetVibrationalAngularMomentum(f,m);
        AnharmonicOptions o;
        o.method=AnharmonicMethod::VCI;
        o.maxQuanta=1;
        o.populatedQuanta=0;
        o.basisQuanta=2;
        const auto s=AnharmonicInfrared(f,o,300.);
        CoupledRotation opt;
        opt.permanentDipole=Vector3d(.45,-.27,.36);
        opt.jobs=1;
        opt.inertiaOrder=4;
        auto get=[&]() {return CoupledTopBands(m,f,s,x,300.,opt,nullptr,1.,1.,IRIntensityUnit::KmPerMol,2);};
        const auto lines=get();
        require(lines.size()>100,"Missing tetra-atomic rotation.");
        const auto op=detail::ProjectRotation(m,f,s,x,opt);
        for (int a=0;a<3;++a)
            require(op.coriolis[a].norm()>1.e-6 && op.coriolis[a].isApprox(-op.coriolis[a].transpose()) &&
                op.B[a][(a+1)%3].norm()>1.e-6,"Inactive Coriolis or off-diagonal inertia tensor.");
        opt.jobs=2;
        m.axes.col(1)*=-1.;
        SetVibrationalAngularMomentum(f,m);
        const auto flipped=get();
        require(lines.size()==flipped.size(),"Top line count changed with a principal axis sign.");
        for (size_t i=0;i<lines.size();++i)
            require(std::abs(lines[i].weight-flipped[i].weight)<1.e-9 &&
                std::abs(lines[i].wavenumberCm-flipped[i].wavenumberCm)<1.e-8,
                "Non-planar rotor depends on handedness or threading.");
        opt.coriolis=false;
        const auto control=get();
        auto moment=[](const auto& rows) {
            double sum=0.;
            for (const auto& l:rows) sum+=l.wavenumberCm*l.weight;
            return sum;
        };
        require(std::abs(moment(control)-moment(lines))>1.e-3,"Coriolis switch did not change top spectrum.");
        std::atomic_bool stop{true};
        try { CoupledTopBands(m,f,s,x,300.,opt,&stop); }
        catch (const std::runtime_error&) { return; }
        throw std::runtime_error("General top ignored cancellation.");
    }

    void checkContours(const Example& e) {
        AnharmonicOptions options;
        options.method=AnharmonicMethod::VCI;
        options.basisQuanta=3;
        options.maxQuanta=2;
        const auto& m=e.modes;
        const auto& f=e.field;
        const auto cold=AnharmonicInfrared(f,options,0.);
        const auto lines=WaterRovibrationalBands(m,f,cold,0.);
        require(lines.size()==3,"Missing cold water fundamentals.");
        for (const auto& line:lines) {
            const auto& t=cold.lines[line.mode];
            const int axis=cold.levels[t.upper].quanta[e.odd] ? 0 : 1;
            const double shift=m.rotationalCm[1-axis]+m.rotationalCm[2];
            require(line.lowerJ==0 && line.upperJ==1 && line.upperSublevel==axis &&
                std::abs(line.wavenumberCm-t.wavenumberCm-shift)<1.e-9 &&
                std::abs(line.weight-t.weight)<1.e-14,"Incorrect cold water transition.");
        }
        constexpr double temperature=296.;
        const double kT=temperature*BoltzmannHartreePerK*Spectral::wavenumberPerHartree;
        const auto spectrum=AnharmonicInfrared(f,options,temperature);
        const auto warm=WaterRovibrationalBands(m,f,spectrum,temperature,nullptr,IRIntensityUnit::KmPerMol,4);
        std::vector<std::array<double,3>> sums(spectrum.lines.size());
        for (const auto& line:warm) {
            const auto& t=spectrum.lines[line.mode];
            const int lower=spectrum.levels[t.lower].quanta[e.odd]%2;
            const int upper=spectrum.levels[t.upper].quanta[e.odd]%2;
            require(line.lowerJ<=4 && std::abs(line.lowerJ-line.upperJ)<=1 &&
                line.exchangeParity==exchange(line.lowerJ,line.lowerSublevel) &&
                line.exchangeParity*exchange(line.upperJ,line.upperSublevel)==(lower==upper ? 1 : -1),
                "Water rotation violated proton exchange selection rules.");
            auto& w=sums[line.mode];
            w[0]+=line.weight;
            const double relative=line.weight/(line.wavenumberCm*(-std::expm1(-line.wavenumberCm/kT)));
            if (!line.lowerJ) w[1]+=relative;
            if (line.lowerJ==1 && line.lowerSublevel==0) w[2]+=relative;
        }
        bool oddHot=false;
        for (std::size_t k=0;k<sums.size();++k) {
            const auto& t=spectrum.lines[k];
            const bool odd=spectrum.levels[t.lower].quanta[e.odd]%2;
            oddHot|=odd;
            const double first=(odd ? 1. : 9.)*std::exp(-(m.rotationalCm[1]+m.rotationalCm[2])/kT);
            require(std::abs(sums[k][0]-t.weight*IRKmPerMolFactor)<1.e-10 &&
                std::abs(sums[k][2]/sums[k][1]-first)<1.e-10,
                "Incorrect net area, magnetic degeneracy or ortho/para population.");
        }
        require(oddHot,"No asymmetric-stretch hot band tested.");
        const auto x=CoordinatesBohr(e.molecule);
        const auto constants=WaterRotationalConstants(m,f,spectrum,x);
        const auto varied=WaterRovibrationalBands(m,f,spectrum,temperature,nullptr,IRIntensityUnit::KmPerMol,4,x);
        std::vector<double> intensity(sums.size());
        bool splitQ=false;
        for (const auto& line:varied) {
            const auto& t=spectrum.lines[line.mode];
            intensity[line.mode]+=line.weight;
            if (t.lower==0 && !line.lowerJ) {
                const int axis=line.upperSublevel;
                const double expected=constants.col(t.upper).sum()-constants(axis,t.upper);
                require(std::abs(line.wavenumberCm-t.wavenumberCm-expected)<1.e-9,
                    "Cold rotational shift did not use the upper VCI inertia.");
            }
            if (t.lower==0 && line.lowerJ==1 && line.upperJ==1) {
                const double expected=constants.col(t.upper).sum()-constants(line.upperSublevel,t.upper)
                    -constants.col(t.lower).sum()+constants(line.lowerSublevel,t.lower);
                const double rigid=m.rotationalCm[line.lowerSublevel]-m.rotationalCm[line.upperSublevel];
                require(std::abs(line.wavenumberCm-t.wavenumberCm-expected)<1.e-9,
                    "Water Q branch does not use both VCI inertias.");
                if (std::abs(expected-rigid)>1.e-5) splitQ=true;
            }
        }
        require(splitQ,"Missing water Q branches with state-dependent rotation.");
        for (std::size_t k=0;k<intensity.size();++k)
            require(std::abs(intensity[k]-sums[k][0])<1.e-10,"VCI averaging changed a water band area.");
        auto reversed=m;
        reversed.axes.col(0)*=-1.;
        reversed.modes.col(1)*=-1.;
        const auto automatic=WaterRovibrationalBands(reversed,f,spectrum,temperature);
        std::vector<double> area(sums.size());
        for (const auto& line:automatic) area[line.mode]+=line.weight;
        for (std::size_t k=0;k<area.size();++k)
            require(std::abs(area[k]-spectrum.lines[k].weight)<1.e-12,"Lost thermal VCI area.");
        std::atomic_bool stop{true};
        try { WaterRovibrationalBands(m,f,spectrum,temperature,&stop); }
        catch (const std::runtime_error&) { return; }
        throw std::runtime_error("Water rotor ignored cancellation.");
    }
}

void RunWaterRotationTests() {
    checkLadder();
    checkRecoupling();
    Example e;
    require(SupportsWaterRotation(e.molecule),"Valid H2O rejected.");
    auto mass=e.modes.massesU;
    mass[0]=2.014;
    require(!SupportsWaterRotation(e.molecule,mass),"Accepted HDO as ordinary H2O.");
    checkAverages(e);
    checkCoupling(e);
    generalRotation(e);
    nonplanarRotation();
    e.molecule.betaElectrons=4;
    require(!SupportsWaterRotation(e.molecule),"Accepted charged water.");
    checkContours(e);
}
