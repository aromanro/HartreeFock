#include "WaterField.h"
#include "WaterRotation.h"
#include "CoupledRotation.h"
#include "WaterCollisions.h"
#include "MolecularCollisions.h"
#include "PropertyJob.h"
#include "InfraredMeasurement.h"
#include "Basis.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <fstream>
#include <iostream>
#include <map>
#include <numbers>
#include <sstream>
#include <filesystem>

using namespace HartreeFock;
namespace {
water::Grid openGrid(const std::filesystem::path& path,bool correction) {
    std::ifstream in(path);
    return water::load(in,correction);
}
AnharmonicOptions options(int cutoff) {
    AnharmonicOptions o;
    o.method=AnharmonicMethod::VCI;
    o.basisQuanta=cutoff;
    o.maxQuanta=5;
    o.populatedQuanta=2;
    return o;
}
void origins(const SurfaceSpec& s,const std::filesystem::path& data,const std::filesystem::path& dest) {
    std::ofstream out(dest/"origins.csv"),geo(dest/"geometry.csv"),rot(dest/"rotors.csv");
    for(auto* fp:{&out,&geo,&rot}) {
        fp->exceptions(std::ios::failbit|std::ios::badbit);
        *fp<<std::setprecision(13);
    }
    out<<"model,cutoff,v1,v2,v3,cm_inv,km_mol,character\n";
    rot<<"model,cutoff,v1,v2,v3,A_cm,B_cm,C_cm\n";
    geo<<"model,oh_angstrom,hoh_deg,energy_hartree,dipole_debye,harmonic_v1,harmonic_v2,harmonic_v3,A_cm,B_cm,C_cm\n";
    for(const std::string name:{"mp2","composite","fine","quartic"}) {
        const auto mp=openGrid(data/(name=="fine" ? "mp2-fine.field" : "mp2.field"),false);
        std::optional<water::Grid> cc;
        if(name!="mp2") cc=openGrid(data/(name=="fine" ? "delta-fine.field" : "delta.field"),true);
        auto model=water::assemble(s,mp,cc ? &*cc : nullptr);
        if(name=="quartic") model.field.higherPotential.clear();
        const auto& f=model.field;
        const auto& g=model.geometry;
        // Standard v1, v2, v3 labels assume bend, symmetric stretch and
        // antisymmetric stretch in increasing harmonic frequency order.
        Eigen::Index antisymmetric;
        f.dipole1.row(0).cwiseAbs().maxCoeff(&antisymmetric);
        if(antisymmetric!=2)
            throw std::runtime_error("Check the H2O mode order before assigning labels.");
        geo<<name<<','<<g.bond()<<','<<g.angle()<<','<<model.energy<<','<<model.dipole*DebyePerAtomicUnit;
        for(int i:{1,0,2}) geo<<','<<f.frequenciesCm[i];
        for(double b:model.modes.rotationalCm) geo<<','<<b;
        geo<<std::endl;
        for(int n:{8,10,12}) {
            const auto vci=AnharmonicInfrared(f,options(n),0.);
            const auto constants=WaterRotationalConstants(model.modes,f,vci,g.coordinates());
            for(size_t i=0;i<vci.levels.size();++i) {
                const auto& level=vci.levels[i];
                const auto& q=level.quanta;
                const double nu=level.energyCm-vci.levels[0].energyCm;
                if(nu>8000.) continue;
                rot<<name<<','<<n<<','<<q[1]<<','<<q[0]<<','<<q[2];
                for(double b:constants.col(i)) rot<<','<<b;
                rot<<'\n';
                if(!i) continue;
                double intensity=0.;
                for(const auto& l:vci.lines) if(!l.lower && l.upper==int(i)) intensity+=l.weight*IRKmPerMolFactor;
                out<<name<<','<<n<<','<<q[1]<<','<<q[0]<<','<<q[2]<<','<<nu<<','<<intensity<<','<<level.character<<'\n';
            }
        }
    }
}

PropertyResult archived(const SurfaceSpec& s,const std::filesystem::path& data,bool composite) {
    PropertyJob j;
    j.task=PropertyTask::AnharmonicIR;
    j.surface=s;
    j.surface.dipoleMethod=DipoleMethod::RelaxedMP2;
    auto& grid=j.waterGrid.emplace();
    const auto utf8=[](auto path) {
        const auto bytes=path.u8string();
        return std::string(bytes.begin(),bytes.end());
    };
    grid.fieldPath=utf8(data/"mp2.field");
    if(composite) grid.correctionPath=utf8(data/"delta.field");
    return CalculateProperties(j);
}

PropertyDisplay bendSettings() {
    PropertyDisplay d;
    d.anharmonic=options(10);
    d.resolveRotation=d.absoluteIR=true;
    d.infrared=WaterCellPreset();
    d.infrared.waterCoupling=false; // reproduce the independent-rotor controls
    d.infrared.waterGrid=true;
    d.infrared.signal=InfraredSignal::Transmission;
    d.rangeEV=Spectral::SpectrumRange{1200,2000}.toEV(Spectral::SpectrumUnit::InverseCentimeter);
    return d;
}

InfraredMeasurement detector(const InfraredOptions& cell) {
    InfraredMeasurement p;
    p.temperatureK=cell.temperatureK;
    p.pressureAtm=cell.pressureBar/1.01325;
    p.columnMolPerCm2=cell.pressureBar*1.e5*cell.lengthMm*1.e-3*cell.moleFraction/(8.31446261815324*p.temperatureK*1.e4);
    p.instrumentFwhmCm=cell.resolutionCm;
    p.jobs=0;
    return p;
}

// Independent refinement of both numerical integrals using the same
// collision law. Reconstruct the entire detector spectrum from the poles.
void audit(const PropertyResult& raw,const PropertyOutput& gas,const InfraredOptions& cell,
           const std::filesystem::path& dest) {
    const auto& m=*raw.waterModes;
    const auto& f=*raw.forceField;
    const auto& v=*gas.anharmonic;
    const auto xyz=CoordinatesBohr(raw.geometry);
    const auto abc=WaterRotationalConstants(m,f,v,xyz).col(0).eval();
    const auto rotor=WaterRovibrationalBands(m,f,v,cell.temperatureK,nullptr,IRIntensityUnit::KmPerMol,{},xyz);
    int last=0;
    for(const auto& l:rotor) last=(std::max)({last,l.lowerJ,l.upperJ});
    const auto normal=WaterSelfCollisions(cell.temperatureK,std::abs(raw.waterDipole),abc,m.exchangeAxis,last);
    const auto fine=WaterSelfCollisions(cell.temperatureK,std::abs(raw.waterDipole),abc,m.exchangeAxis,last,nullptr,12);
    // At 296 K export the complete loss ladder for independent comparisons
    // by quantum number, without reading any observed transitions.
    const auto reference=WaterSelfCollisions(296.,std::abs(raw.waterDipole),abc,m.exchangeAxis,last);
    std::ofstream losses(dest/"losses-296.csv");
    losses.exceptions(std::ios::failbit|std::ios::badbit);
    losses<<"J,Ka,Kc,capture_cm_atm,loss_cm_atm\n"<<std::setprecision(15);
    for(size_t n=0;n<reference.levels.size();++n) {
        const auto& level=reference.levels[n];
        const int j=level.J,i=int(n)-j*j;
        losses<<j<<','<<(i+1)/2<<','<<j-i/2<<','<<reference.capture<<','<<level.loss<<'\n';
    }
    std::ofstream out(dest/"widths.csv");
    out.exceptions(std::ios::failbit|std::ios::badbit);
    out<<"lower_J,lower_Ka,lower_Kc,upper_J,upper_Ka,upper_Kc,cm_inv,km_mol,hwhm_cm_atm,hwhm_refined_cm_atm\n"
       <<std::setprecision(15);
    auto label=[&](int j,int i) { out<<j<<','<<(i+1)/2<<','<<j-i/2<<','; };
    for(const auto& l:rotor) {
        const auto& t=v.lines.at(l.mode);
        if(t.lower || v.levels[t.upper].quanta!=std::vector<int>{1,0,0} ||
           l.wavenumberCm<1200 || l.wavenumberCm>2000 || l.weight<1.e-5) continue;
        const int a=l.lowerJ*l.lowerJ+l.lowerSublevel,b=l.upperJ*l.upperJ+l.upperSublevel;
        label(l.lowerJ,l.lowerSublevel);
        label(l.upperJ,l.upperSublevel);
        out<<l.wavenumberCm<<','<<l.weight<<','<<normal.width(a,b)<<','<<fine.width(a,b)<<'\n';
    }
    const auto lines=WaterGasLines(rotor,m.massesU.sum(),fine,true);
    const auto p=detector(cell);
    std::vector<double> x;
    for(auto [nu,y]:gas.plot.points) x.push_back(nu);
    const auto refined=SampleInfrared(lines,x,p);
    std::ofstream check(dest/"refined.csv");
    check.exceptions(std::ios::failbit|std::ios::badbit);
    check<<"cm_inv,T_mixed_refined\n"<<std::setprecision(17);
    for(size_t i=0;i<x.size();++i) check<<std::round(x[i])<<','<<std::pow(10.,-refined[i])<<'\n';
}

std::vector<double> thinStretch(const PropertyResult& raw,PropertyDisplay d,const std::vector<double>& x) {
    d.infrared.enabled=false;
    d.temperatureK=296.;
    d.rangeEV=Spectral::SpectrumRange{3200,3900}.toEV(Spectral::SpectrumUnit::InverseCentimeter);
    const auto thin=PresentProperties(raw,d);
    std::vector<InfraredLine> lines;
    for(const auto& l:thin.lines)
        lines.push_back({l.energyHartree*Spectral::wavenumberPerHartree,l.weight,raw.waterModes->massesU.sum()});
    InfraredMeasurement p;
    p.temperatureK=d.temperatureK;
    p.instrumentFwhmCm=8.;
    return SampleInfrared(lines,x,p);
}

void spectra(const SurfaceSpec& s,const std::filesystem::path& data,const std::filesystem::path& dest) {
    std::vector<double> x;
    for(int i=3202;i<=3898;i+=4) x.push_back(i);
    std::array<std::vector<double>,2> bend,stretch;
    std::ofstream control(dest/"bend-doppler.csv");
    control.exceptions(std::ios::failbit|std::ios::badbit);
    control<<"cm_inv,T_composite_doppler\n"<<std::setprecision(13);
    for(int i=0;i<2;++i) {
        const auto raw=archived(s,data,i!=0);
        auto d=bendSettings();
        std::cerr<<(i ? "Composite" : "MP2")<<" bend with water self collisions\n";
        const auto gas=PresentProperties(raw,d);
        const auto pos=gas.report.find("State-dependent H2O HWHM");
        if(pos==std::string::npos) throw std::runtime_error("Missing water collision report.");
        std::cerr<<gas.report.substr(pos,gas.report.find("Beer-Lambert",pos)-pos);
        if(gas.plot.points.size()!=801) throw std::runtime_error("Unexpected bend grid.");
        for(const auto& [nu,t]:gas.plot.points) {
            if(std::abs(nu-1200.-bend[i].size())>1.e-7) throw std::runtime_error("Unexpected detector pixel.");
            bend[i].push_back(t);
        }
        if(i) {
            audit(raw,gas,d.infrared,dest);
            d.infrared.waterLineMixing=false;
            const auto state=PresentProperties(raw,d);
            d.infrared.waterStateWidths=false;
            const auto capture=PresentProperties(raw,d);
            std::ofstream models(dest/"collisions.csv");
            models.exceptions(std::ios::failbit|std::ios::badbit);
            models<<"cm_inv,T_capture,T_state,T_mixed\n"<<std::setprecision(17);
            for(size_t k=0;k<bend[i].size();++k) models<<1200+k<<','<<capture.plot.points.at(k).second
                <<','<<state.plot.points.at(k).second<<','<<bend[i][k]<<'\n';
            d.infrared.waterSelfWidth=false;
            d.infrared.hwhmCmPerAtm=0.;
            const auto doppler=PresentProperties(raw,d);
            for(const auto& [nu,t]:doppler.plot.points) control<<std::round(nu)<<','<<t<<'\n';
        }
        std::cerr<<"Bend lines "<<gas.lines.size()<<". Computing optically thin stretch\n";
        stretch[i]=thinStretch(raw,d,x);
    }
    std::ofstream a(dest/"bend.csv"),b(dest/"stretch.csv");
    a.exceptions(std::ios::failbit|std::ios::badbit);
    b.exceptions(std::ios::failbit|std::ios::badbit);
    a<<"cm_inv,T_mp2,T_composite\n"<<std::setprecision(13);
    b<<"cm_inv,I_mp2,I_composite\n"<<std::setprecision(13);
    for(int i=0;i<=800;++i) a<<1200+i<<','<<bend[0][i]<<','<<bend[1][i]<<'\n';
    for(size_t i=0;i<x.size();++i) b<<x[i]<<','<<stretch[0][i]<<','<<stretch[1][i]<<'\n';
}

// General equilibrium rotor. Keep the same VCI transition indices for
// both spin sectors and both intensity models, including weak hot bands.
std::vector<RotationalLine> generalRotor(const NormalModes& bands,const AnharmonicSpectrum& v,
        double temperature,bool hw,std::ostream& checks) {
    constexpr double floor=1.e-10; // km/mol, after applying any intensity correction
    // The asymmetric stretch is mode 2 on these grids. Count its quanta
    // across each whole VCI eigenstate to determine proton exchange parity.
    std::vector<bool> odd(v.levels.size());
    for(size_t i=0;i<v.levels.size();++i) {
        double weight=0.;
        for(Eigen::Index r=0;r<v.basis.rows();++r)
            if(v.basis(r,2)%2) weight+=std::pow(v.coefficients(r,i),2);
        if(v.levels[i].population>0. && weight>1.e-7 && weight<1.-1.e-7)
            throw std::runtime_error("Ambiguous exchange parity of a populated VCI state.");
        odd[i]=weight>.5;
    }
    double input=0.,discardedBands=0.,resolved=0.,discardedLines=0.,retained=0.,low=0.,high=0.;
    std::vector<double> area(v.lines.size());
    std::vector<RotationalLine> lines;
    for(bool antisymmetric:{false,true}) {
        auto b=bands;
        if(!hw) b.hermanWallis.clear();
        for(size_t k=0;k<v.lines.size();++k)
            if(odd[v.lines[k].lower]!=antisymmetric) b.intensities[k]=0.;
        // The product of vibrational and rotational parities sets the
        // spin multiplicity. For an odd lower vibration the weights swap.
        const auto part=RotationalBands(b,temperature,nullptr,antisymmetric ? 3. : 1.,
            antisymmetric ? 1. : 3.,IRIntensityUnit::KmPerMol,{},LinearPolarization::TransitionDipole);
        for(const auto& l:part) {
            const auto& t=v.lines.at(l.mode);
            if(odd[t.lower]!=antisymmetric || !std::isfinite(l.weight) || l.weight<0.)
                throw std::runtime_error("Invalid rotational component or spin sector.");
            area[l.mode]+=l.weight;
            if(l.weight<floor) { discardedLines+=l.weight; continue; }
            if(!t.lower && t.upper==1) (l.wavenumberCm<t.wavenumberCm ? low : high)+=l.weight;
            retained+=l.weight;
            lines.push_back(l);
        }
    }
    for(size_t k=0;k<v.lines.size();++k) {
        const double strength=v.lines[k].weight*IRKmPerMolFactor;
        input+=strength;
        resolved+=area[k];
        if(!area[k]) discardedBands+=strength;
        else if(!hw && std::abs(area[k]-strength)>1.e-8*strength)
            throw std::runtime_error("Rotational splitting changed a VCI band area.");
    }
    if(lines.empty() || !(discardedBands<1.e-9*input && discardedLines<1.e-7*resolved) ||
       std::abs(resolved-discardedLines-retained)>1.e-9*resolved)
        throw std::runtime_error("Excessive water line pruning.");
    checks<<temperature<<','<<(hw ? "herman_wallis" : "rigid")<<','<<v.omittedPopulation<<','
          <<input<<','<<discardedBands<<','<<resolved<<','<<discardedLines<<','<<retained<<','<<lines.size()
          <<','<<low<<','<<high<<'\n';
    return lines;
}

// Use identical detector grids, masses and state-dependent water widths
// for the equilibrium, first-order and coupled-rotor comparisons.
void samplePair(const std::filesystem::path& dest,bool bend,const InfraredMeasurement& p,
                const PropertyResult& raw,const AnharmonicSpectrum& v,
                const std::array<std::vector<RotationalLine>,2>& rotor,bool coupled) {
    const auto& m=*raw.waterModes;
    std::vector<double> grid;
    if(bend) for(int i=1200;i<=2000;++i) grid.push_back(i);
    else for(int i=3202;i<=3898;i+=4) grid.push_back(i);
    WaterCollisionRates widths;
    if(bend) {
        int last=0;
        for(const auto& model:rotor)
            for(const auto& l:model) last=(std::max)({last,l.lowerJ,l.upperJ});
        const auto abc=WaterRotationalConstants(m,*raw.forceField,v,CoordinatesBohr(raw.geometry)).col(0).eval();
        widths=WaterSelfCollisions(p.temperatureK,std::abs(raw.waterDipole),abc,m.exchangeAxis,last);
    }
    std::array<std::vector<double>,2> values;
    for(int i=0;i<2;++i) {
        std::vector<InfraredLine> lines;
        if(bend) lines=WaterGasLines(rotor[i],m.massesU.sum(),widths,false);
        else for(const auto& l:rotor[i]) lines.push_back({l.wavenumberCm,l.weight,m.massesU.sum()});
        values[i]=SampleInfrared(lines,grid,p);
        if(bend) for(auto& y:values[i]) y=std::pow(10.,-y);
    }
    const std::string prefix=coupled ? "top-" : "hw-";
    std::ofstream out(dest/(prefix+(bend ? "bend.csv" : "stretch.csv")));
    out.exceptions(std::ios::failbit|std::ios::badbit);
    if(coupled) out<<(bend ? "cm_inv,T_no_coriolis,T_coupled\n" : "cm_inv,I_no_coriolis,I_coupled\n");
    else out<<(bend ? "cm_inv,T_rigid,T_hw\n" : "cm_inv,I_rigid,I_hw\n");
    out<<std::setprecision(15);
    for(size_t i=0;i<grid.size();++i) out<<grid[i]<<','<<values[0][i]<<','<<values[1][i]<<'\n';
}

void hermanWallis(const SurfaceSpec& s,const std::filesystem::path& data,const std::filesystem::path& dest,int cutoff) {
    if(cutoff<5 || cutoff>13) throw std::invalid_argument("Use 5 through 13 basis quanta for complete H2O VCI.");
    const auto raw=archived(s,data,true);
    const auto& m=*raw.waterModes;
    const auto& f=*raw.forceField;
    const auto xyz=CoordinatesBohr(raw.geometry);
    Eigen::Index antisymmetric;
    f.dipole1.row(0).cwiseAbs().maxCoeff(&antisymmetric);
    if(m.exchangeAxis!=1 || antisymmetric!=2)
        throw std::runtime_error("Expected the archived water axes and mode order.");
    std::ofstream checks(dest/"hw-checks.csv");
    checks.exceptions(std::ios::failbit|std::ios::badbit);
    checks<<"temperature_K,model,omitted_population,input_km_mol,dropped_bands_km_mol,"
        "resolved_km_mol,dropped_lines_km_mol,kept_km_mol,lines,bend_below_km_mol,bend_above_km_mol\n"
        <<std::setprecision(15);
    const auto cell=WaterCellPreset();
    for(bool bend:{true,false}) {
        auto p=bend ? detector(cell) : InfraredMeasurement{};
        if(!bend) { p.temperatureK=296.; p.instrumentFwhmCm=8.; p.jobs=0; }
        const auto v=AnharmonicInfrared(f,options(cutoff),p.temperatureK);
        const auto bands=VCIRotorBands(m,f,v,xyz,Eigen::Vector3d::UnitY()*raw.waterDipole);
        if(bands.hermanWallis.size()!=v.lines.size() || v.levels.at(1).quanta!=std::vector<int>{1,0,0})
            throw std::runtime_error("Missing intensity corrections or unexpected bend assignment.");
        std::array<std::vector<RotationalLine>,2> rotor;
        for(int i=0;i<2;++i) {
            std::cerr<<p.temperatureK<<" K, general rotor "<<(i ? "with" : "without")<<" Herman-Wallis\n";
            rotor[i]=generalRotor(bands,v,p.temperatureK,i!=0,checks);
        }
        samplePair(dest,bend,p,raw,v,rotor,false);
    }
}

// Keep the full centrifugal operator in both calculations. Disable only
// the off-diagonal coupling between J and vibrational angular momentum
// in the control. The J=0 eigenstates, energies and dipoles are shared.
void coupledTop(const SurfaceSpec& s,const std::filesystem::path& data,const std::filesystem::path& dest,int states) {
    const auto raw=archived(s,data,true);
    const auto& m=*raw.waterModes;
    const auto& f=*raw.forceField;
    const auto xyz=CoordinatesBohr(raw.geometry);
    CoupledRotation opt;
    opt.permanentDipole=Eigen::Vector3d::UnitY()*raw.waterDipole;
    opt.states=states;
    std::ofstream out(dest/"top-checks.csv");
    out.exceptions(std::ios::failbit|std::ios::badbit);
    out<<"temperature_K,model,states,order,origin_cm_inv,below,above,outside,km_mol\n"<<std::setprecision(14);
    for(bool bend:{true,false}) {
        auto p=bend ? detector(WaterCellPreset()) : InfraredMeasurement{};
        if(!bend) { p.temperatureK=296.; p.instrumentFwhmCm=8.; p.jobs=0; }
        const auto v=AnharmonicInfrared(f,options(10),p.temperatureK);
        if(v.levels.at(1).quanta!=std::vector<int>{1,0,0} || m.exchangeAxis!=1 || states>int(v.levels.size()))
            throw std::runtime_error("Check the H2O axes, bend assignment or requested number of states.");
        const double origin=v.levels[1].energyCm-v.levels[0].energyCm;
        std::array<std::vector<RotationalLine>,2> rotor;
        for(int i=0;i<2;++i) {
            opt.coriolis=i!=0;
            const char* model=opt.coriolis ? "coupled" : "no_coriolis";
            std::cerr<<p.temperatureK<<" K, "<<states<<" states, general top "<<model<<'\n';
            rotor[i]=CoupledTopBands(m,f,v,xyz,p.temperatureK,opt,nullptr,1.,3.,IRIntensityUnit::KmPerMol);
            double below=0.,above=0.,outside=0.;
            for(const auto& l:rotor[i]) {
                const auto& t=v.lines.at(l.mode);
                if(t.lower || t.upper!=1) continue;
                const double nu=l.wavenumberCm;
                (nu<1200 || nu>2000 ? outside : nu<origin ? below : above)+=l.weight;
            }
            if(!(below>0. && above>0.)) throw std::runtime_error("Missing water bend components.");
            out<<p.temperatureK<<','<<model<<','<<states<<','<<opt.inertiaOrder<<','<<origin<<','
               <<below<<','<<above<<','<<outside<<','<<below+above+outside<<'\n';
        }
        samplePair(dest,bend,p,raw,v,rotor,true);
    }
}

// Break exchange symmetry by isotope substitution without resampling the
// Born-Oppenheimer surface. Emit all ground rotational terms through J=8.
// No list of observed frequencies or transition labels enters this step.
void waterIsotopes(const SurfaceSpec& s,const std::filesystem::path& data,const std::filesystem::path& dest,int states) {
    const auto mp=openGrid(data/"mp2.field",false),cc=openGrid(data/"delta.field",true);
    std::ofstream out(dest/"isotope-rotation.csv"),origins(dest/"hdo-origins.csv");
    for(auto* fp:{&out,&origins}) {
        fp->exceptions(std::ios::failbit|std::ios::badbit);
        *fp<<std::setprecision(14);
    }
    out<<"model,J,Ka,Kc,rigid_cm_inv,no_coriolis_cm_inv,coupled_cm_inv\n";
    origins<<"v_OD,v_bend,v_OH,cm_inv,character\n";
    constexpr int last=8;
    constexpr double D=2.01410177812;
    for(const std::string name:{"HDO","D2O","HD18O"}) {
        std::cerr<<name<<", "<<states<<" states, rotational levels through J="<<last<<'\n';
        auto mass=IsotopeMasses(s.molecule);
        mass[2]=D;
        if(name=="D2O") mass[1]=D;
        if(name=="HD18O") mass[0]=17.99915961286;
        const auto model=water::assemble(s,mp,&cc,mass);
        const auto& m=model.modes;
        if((m.exchangeAxis>=0)!=(name=="D2O"))
            throw std::runtime_error("Incorrect exchange symmetry for deuterated water.");
        const auto v=AnharmonicInfrared(model.field,options(10),300.);
        if(name=="HDO") for(const auto& l:v.levels) {
            const double gap=l.energyCm-v.levels[0].energyCm;
            if(gap>0. && gap<4000.)
                origins<<l.quanta[1]<<','<<l.quanta[0]<<','<<l.quanta[2]<<','<<gap<<','<<l.character<<'\n';
        }
        CoupledRotation opt;
        opt.states=states;
        opt.permanentDipole=Eigen::Vector3d::UnitY()*model.dipole;
        const auto rigid=MultipoleLadder(m,m.axes.transpose()*opt.permanentDipole,Eigen::Matrix3d::Zero(),1,last);
        std::array<Eigen::VectorXd,2> energies;
        for(int i=0;i<2;++i) {
            opt.coriolis=i!=0;
            const auto lines=CoupledTopBands(m,model.field,v,model.geometry.coordinates(),300.,opt,
                nullptr,name=="D2O" ? 2. : 1.,1.,IRIntensityUnit::KmPerMol,last,&energies[i]);
            if(lines.empty() || energies[i].size()!=int(rigid.size()) || !energies[i].allFinite())
                throw std::runtime_error("Incomplete rotational terms for deuterated water.");
        }
        for(size_t k=0;k<rigid.size();++k) {
            const auto& r=rigid[k];
            out<<name<<','<<r.J<<','<<(r.sublevel+1)/2<<','<<r.J-r.sublevel/2<<','<<r.energyCm
               <<','<<energies[0][k]<<','<<energies[1][k]<<'\n';
        }
    }
}

// Use the same calculated origins and gas cell throughout. The original
// spectra command remains the independent-rotor control.
void coupled(const SurfaceSpec& s,const std::filesystem::path& data,const std::filesystem::path& dest) {
    const auto raw=archived(s,data,true);
    auto d=bendSettings();
    d.infrared.waterCoupling=true;
    const auto mixed=PresentProperties(raw,d);
    if(mixed.report.find("Coupled H2O rotation")==std::string::npos)
        throw std::runtime_error("Missing coupled water rotation.");
    d.infrared.waterLineMixing=false;
    const auto state=PresentProperties(raw,d);
    std::ofstream a(dest/"coupled-bend.csv"),b(dest/"coupled-stretch.csv"),c(dest/"branches.csv");
    for(auto* fp:{&a,&b,&c}) {
        fp->exceptions(std::ios::failbit|std::ios::badbit);
        *fp<<std::setprecision(14);
    }
    a<<"cm_inv,T_state,T_mixed\n";
    for(size_t i=0;i<801;++i) a<<1200+i<<','<<state.plot.points.at(i).second
        <<','<<mixed.plot.points.at(i).second<<'\n';

    std::vector<double> x;
    for(int i=3202;i<=3898;i+=4) x.push_back(i);
    const auto intensity=thinStretch(raw,d,x);
    b<<"cm_inv,I_coupled\n";
    for(size_t i=0;i<x.size();++i) b<<x[i]<<','<<intensity[i]<<'\n';

    const auto& v=*state.anharmonic;
    const double origin=v.levels[1].energyCm-v.levels[0].energyCm;
    c<<"model,states,order,max_lower_J,origin_cm_inv,below,above,outside,km_mol\n";
    auto auditBand=[&](const char* name,const std::optional<WaterCoupling>& opt) {
        const auto rotor=WaterRovibrationalBands(*raw.waterModes,*raw.forceField,v,d.infrared.temperatureK,
            nullptr,IRIntensityUnit::KmPerMol,{},CoordinatesBohr(raw.geometry),opt);
        double lo=0.,hi=0.,out=0.;
        for(const auto& l:rotor) {
            const auto& t=v.lines.at(l.mode);
            if(t.lower || t.upper!=1) continue;
            const double nu=l.wavenumberCm;
            (nu<1200 || nu>2000 ? out : nu<origin ? lo : hi)+=l.weight;
        }
        c<<name<<','<<(opt ? opt->states : 0)<<','<<(opt ? opt->inertiaOrder : 2)<<','
         <<(opt ? opt->lowerJLimit(d.infrared.temperatureK,*raw.waterModes) : 0)<<','
         <<origin<<','<<lo<<','<<hi<<','<<out<<','<<lo+hi+out<<'\n';
        std::cerr<<name<<"  "<<lo<<"  "<<hi<<"  "<<lo+hi+out<<" km/mol\n";
    };
    auditBand("independent",{});
    WaterCoupling opt;
    opt.permanentDipole=Eigen::Vector3d::UnitY()*raw.waterDipole;
    auditBand("coupled",opt);
    auto control=opt;
    control.permanentDipole.setZero();
    auditBand("omit_permanent",control);
    control=opt;
    for(int degree:{2,4,6}) {
        control.inertiaOrder=degree;
        auditBand("inertia",control);
    }
    control=opt;
    control.states=60;
    control.maxJ=22;
    auditBand("larger",control);
}

// Convergence of the optical calculation alone. Preserve the full VCI
// populations but only expand the four bands affected by coupling.
void rotationAudit(const SurfaceSpec& s,const std::filesystem::path& data,const std::filesystem::path& dest) {
    const auto raw=archived(s,data,true);
    const auto& m=*raw.waterModes;
    const auto& f=*raw.forceField;
    const auto x=CoordinatesBohr(raw.geometry);
    const auto spectrum=[&](double temperature) {
        auto v=AnharmonicInfrared(f,options(10),temperature);
        std::erase_if(v.lines,[](const auto& t){return t.lower || t.upper>4;});
        if(v.lines.size()!=4 || v.levels.at(4).quanta!=std::vector<int>{0,0,1})
            throw std::runtime_error("Expected the asymmetric stretch as the fourth excited water level.");
        return v;
    };
    WaterCoupling opt;
    opt.permanentDipole=Eigen::Vector3d::UnitY()*raw.waterDipole;
    const auto v=spectrum(296.);
    using Key=std::array<int,3>; // lower J and the two sublevel indices
    std::map<Key,std::array<double,5>> positions;
    std::map<Key,double> weights;
    std::array<double,7> peak{};
    const int full=int(v.levels.size());
    const std::array<int,5> sizes{20,21,32,opt.states,full};
    for(size_t col=0;col<sizes.size();++col) {
        auto test=opt;
        test.states=sizes[col];
        const auto lines=WaterRovibrationalBands(m,f,v,296.,nullptr,IRIntensityUnit::KmPerMol,6,x,test);
        for(const auto& l:lines) {
            if(v.lines.at(l.mode).upper!=4 || l.upperJ!=l.lowerJ+1) continue;
            const Key key{l.lowerJ,l.lowerSublevel,l.upperSublevel};
            positions[key][col]=l.wavenumberCm;
            if(test.states==full) {
                weights[key]=l.weight;
                peak[l.lowerJ]=(std::max)(peak[l.lowerJ],l.weight);
            }
        }
    }
    std::ofstream stretch(dest/"stretch-convergence.csv"),hot(dest/"hot-rotation.csv");
    for(auto* fp:{&stretch,&hot}) {
        fp->exceptions(std::ios::failbit|std::ios::badbit);
        *fp<<std::setprecision(14);
    }
    stretch<<"lower_J,lower_Ka,lower_Kc,upper_J,upper_Ka,upper_Kc,relative_to_strongest";
    for(int n:sizes) stretch<<",cm_inv_"<<n;
    stretch<<'\n';
    for(const auto& [key,weight]:weights) {
        const auto [j,i,k]=key;
        if(weight<.01*peak[j]) continue;
        stretch<<j<<','<<(i+1)/2<<','<<j-i/2<<','<<j+1<<','<<(k+1)/2<<','<<j+1-k/2<<','<<weight/peak[j];
        for(double nu:positions.at(key)) {
            if(!(nu>0.)) throw std::runtime_error("Missing water R-line assignment.");
            stretch<<','<<nu;
        }
        stretch<<'\n';
    }
    hot<<"temperature_K,states,max_lower_J,km_mol_19_to_20,km_mol_20_to_19,km_mol_four_bands\n";
    for(double temperature:{294.2,600.,1000.,2000.}) {
        const auto warm=spectrum(temperature);
        auto sum=[&](const WaterCoupling& test) {
            double up=0.,down=0.,total=0.;
            for(const auto& l:WaterRovibrationalBands(m,f,warm,temperature,nullptr,IRIntensityUnit::KmPerMol,{},x,test)) {
                if(l.lowerJ==19 && l.upperJ==20) up+=l.weight;
                if(l.lowerJ==20 && l.upperJ==19) down+=l.weight;
                total+=l.weight;
            }
            hot<<temperature<<','<<test.states<<','<<test.lowerJLimit(temperature,m)<<','
               <<up<<','<<down<<','<<total<<'\n';
        };
        sum(opt);
        if(temperature==1000. || temperature==2000.) {
            auto test=opt;
            test.states=20;
            sum(test);
            test=opt;
            test.maxJ=temperature==1000. ? 28 : 38;
            sum(test);
        }
    }
}

// Keep VCI shifts and intensities. Both optical sides of a transfer
// rectangle need the eigenvector phases used for its two collision sides.
// In the H2O b,c,a quantization frame a b-type line is real, a-type
// imaginary. Any common vibrational sign cancels within the band.
void equilibriumPhases(std::vector<RotationalLine>& lines,const NormalModes& m,int last,std::ostream& log) {
    if(m.exchangeAxis!=1) throw std::runtime_error("Expected the water bisector on the b axis.");
    WaterMolecularPhases(lines,m,last);
    size_t parallel=0,transverse=0;
    double omitted=0.;
    for(const auto& line:lines) {
        if(line.opticalAmplitude==0.) omitted+=line.weight;
        else if(std::abs(line.opticalAmplitude.imag())>std::abs(line.opticalAmplitude.real())) ++transverse;
        else ++parallel;
    }
    log<<"Equilibrium optical phases, b-type "<<parallel<<", a-type "<<transverse
       <<", unassigned (width only) "<<lines.size()-parallel-transverse
       <<"\nUnassigned strength (km/mol) "<<omitted<<'\n';
}

// Exercise the complete property workflow independently of the direct
// collision calculation. Auto should find the correction on the water grid.
void checkProperty(PropertyJob job,PropertyDisplay display,const Chemistry::Basis& correction,
                   const std::vector<double>& x,const std::array<std::vector<double>,4>& absorbance) {
    job.jobs=display.jobs;
    job.molecularCollisions=true;
    auto& cell=display.infrared;
    cell.waterSelfWidth=cell.waterStateWidths=cell.waterLineMixing=false;
    cell.molecularWidths=cell.molecularStateWidths=true;
    for(int variant=0;variant<2;++variant) {
        const auto method=variant ? CollisionMomentMethod::Composite : CollisionMomentMethod::MP2;
        if(variant) {
            job.moments.method.reset();
            job.momentCorrection=correction;
        } else job.moments.method=method;
        cell.moments=job.moments;
        const auto raw=CalculateProperties(job);
        if(!raw.molecularParameters || raw.molecularParameters->momentMethod!=method)
            throw std::runtime_error("Property job selected the wrong collision moments.");
        for(int mixed=0;mixed<2;++mixed) {
            cell.molecularLineMixing=mixed!=0;
            const auto result=PresentProperties(raw,display);
            if(result.plot.points.size()!=x.size()) throw std::runtime_error("Property detector size changed.");
            double maximum=0.;
            for(size_t i=0;i<x.size();++i) {
                const auto [nu,t]=result.plot.points[i];
                const double expected=std::exp(-std::numbers::ln10*absorbance[2*variant+mixed].at(i));
                if(!(std::abs(nu-x[i])<=1.e-9 && std::abs(t-expected)<=1.e-9))
                    throw std::runtime_error("Property transmission mismatch at sample "+std::to_string(i));
                maximum=(std::max)(maximum,std::abs(t-expected));
            }
            std::cerr<<(variant ? "Auto composite" : "MP2")<<(mixed ? " mixed" : " widths")
                     <<"  PropertyJob checked "<<x.size()<<" samples, max |delta T| "<<maximum<<'\n';
        }
    }
}

void generalized(const SurfaceSpec& s,const std::filesystem::path& basis,const std::filesystem::path& data,
                 const std::filesystem::path& dest,const std::filesystem::path& correction={},bool verify=false) {
    const bool correlated=!correction.empty();
    const auto raw=archived(s,data,true);
    auto d=bendSettings();
    if(correlated) d.jobs=s.jobs;
    const auto& cell=d.infrared;
    const auto& m=*raw.waterModes;
    const auto xyz=CoordinatesBohr(raw.geometry);
    CollisionMomentOptions moments;
    Chemistry::Basis small;
    if(correlated) {
        small.Load(correction.string());
        moments.method=CollisionMomentMethod::Composite;
        moments.correctionBasis=&small;
        moments.jobs=s.jobs;
    }
    std::cerr<<(correlated ? "Correlated" : "RHF")<<" moments and TDHF response at the corrected minimum\n";
    const auto full=CalculateCollisionParameters(raw.geometry,m.massesU,nullptr,s.progress,moments);
    if(full.momentMethod!=moments.method) throw std::runtime_error("Unexpected collision moment method.");
    const double mu=full.dipoleAu.norm();
    if(!(mu>0. && std::abs(raw.waterDipole)>0.)) throw std::runtime_error("Missing water dipole.");
    std::cerr<<"Reproducing the original composite VCI bend\n";
    const auto gas=PresentProperties(raw,d);
    std::vector<double> x;
    for(const auto& point:gas.plot.points) {
        if(std::abs(point.first-1200.-x.size())>1.e-7) throw std::runtime_error("Unexpected detector pixel.");
        x.push_back(point.first);
    }
    if(x.size()!=801 || cell.moleFraction!=1. || cell.sincSquared)
        throw std::runtime_error("Expected the original pure-water bend cell.");
    auto rotor=WaterRovibrationalBands(m,*raw.forceField,*gas.anharmonic,cell.temperatureK,
        nullptr,IRIntensityUnit::KmPerMol,{},xyz);
    if(rotor.empty() || rotor.size()!=gas.lines.size()) throw std::runtime_error("VCI line count changed.");
    int last=0;
    double area=0.,maxShift=0.,maxDelta=0.;
    std::vector<std::pair<double,double>> reference;
    for(size_t i=0;i<rotor.size();++i) {
        const auto& l=rotor[i];
        last=(std::max)({last,l.lowerJ,l.upperJ});
        area+=l.weight;
        maxShift=(std::max)(maxShift,std::abs(l.wavenumberCm-gas.lines[i].energyHartree*Spectral::wavenumberPerHartree));
        maxDelta=(std::max)(maxDelta,std::abs(l.weight-gas.lines[i].weight));
        reference.emplace_back(l.wavenumberCm,l.weight);
    }
    if(maxShift>1.e-10 || maxDelta>1.e-12) throw std::runtime_error("Original VCI line positions or strengths changed.");
    std::sort(reference.begin(),reference.end());
    const std::string name=correlated ? "correlated" : "generalized";
    std::ofstream log(dest/(name+"-parameters.txt"));
    log.exceptions(std::ios::failbit|std::ios::badbit);
    auto p=detector(cell);
    p.jobs=d.jobs;
    log<<std::setprecision(15)
       <<"H2-16O  mp2.field + delta.field  VCI(10)  initial/final quanta 2/5\n"
       <<(correlated ? "MP2/TDHF" : "RHF/TDHF")<<" spherical "<<basis.filename().string()
       <<"  AOs "<<raw.geometry.CountNumberOfContractedGaussians();
    if(correlated)
        log<<"\nCCSD(T) minus MP2 correction to both permanent moments, spherical "<<correction.filename().string()
           <<"\nArchived field dipole magnitude (D) "<<std::abs(raw.waterDipole)*DebyePerAtomicUnit;
    log<<"\nCorrected equilibrium O H H (bohr)\n"<<Eigen::Map<const Eigen::Matrix3d>(xyz.data()).transpose()
       <<"\nMass (u) "<<m.massesU.sum()<<", even/odd spin weights 1/3"
       <<"\nCollision equilibrium A B C (cm^-1) "<<m.rotationalCm.transpose();
    if(!correlated)
        log<<"\nRHF dipole a b c (au) "<<full.dipoleAu.transpose()*m.axes
           <<"\nRHF dipole magnitude (D) "<<mu*DebyePerAtomicUnit
           <<"\nComposite dipole magnitude (D) "<<std::abs(raw.waterDipole)*DebyePerAtomicUnit
           <<"\nRHF traceless quadrupole a b c (au, COM, half convention)\n"
           <<m.axes.transpose()*full.quadrupoleAu*m.axes;
    log<<"\nTDHF alpha(0) (au) "<<full.alphaAu
       <<"\nTemperature (K) "<<cell.temperatureK<<", pure water pressure (bar) "<<cell.pressureBar
       <<", path (mm) "<<cell.lengthMm<<", column (mol/cm^2) "<<p.columnMolPerCm2
       <<"\nGaussian FWHM (cm^-1) "<<cell.resolutionCm<<", sampling (cm^-1) 1200 to 2000 by 1"
       <<"\nAll VCI lines "<<rotor.size()<<", integrated strength (km/mol) "<<area<<", max J "<<last
       <<"\nMax change vs original composite positions (cm^-1) "<<maxShift
       <<", strengths (km/mol) "<<maxDelta<<'\n';
    equilibriumPhases(rotor,m,last,log);
    std::array<std::vector<double>,4> traces;
    for(int variant=0;variant<2;++variant) {
        // The original sensitivity check replaces only the RHF dipole
        // magnitude. The correlated comparison changes both permanent
        // moments, for both molecules, at the same corrected geometry.
        auto response=full;
        if(correlated && !variant) {
            response.momentMethod=CollisionMomentMethod::MP2;
            response.dipoleAu=full.mp2DipoleAu;
            response.quadrupoleAu=full.mp2QuadrupoleAu;
        }
        if(!correlated && variant) response.dipoleAu*=std::abs(raw.waterDipole)/mu;
        const char* method=variant ? "Composite" : correlated ? "MP2" : "RHF";
        if(correlated) {
            const Eigen::Vector3d dipole=m.axes.transpose()*response.dipoleAu;
            const Eigen::Matrix3d q=m.axes.transpose()*response.quadrupoleAu*m.axes;
            const Eigen::Matrix3d off=q-q.diagonal().asDiagonal().toDenseMatrix();
            if(!(dipole.norm()>0. && std::hypot(dipole.x(),dipole.z())<1.e-5 && q.norm()>0.
                 && off.norm()<1.e-5 && std::abs(q.trace())<1.e-7))
                throw std::runtime_error("Correlated water moments violate molecular symmetry.");
            log<<"\n"<<method<<" dipole a b c (au) "<<dipole.transpose()
               <<"\n"<<method<<" dipole magnitude (D) "<<dipole.norm()*DebyePerAtomicUnit
               <<"\n"<<method<<" traceless quadrupole a b c (au, COM, half convention)\n"<<q<<'\n';
        }
        std::cerr<<"Molecular self collisions with "<<method<<(correlated ? " moments\n" : " dipole\n");
        const auto rates=MolecularCollisions({m,response,1.,3.},nullptr,1.,p.temperatureK,last,0,nullptr,p.jobs);
        log<<"\n"<<method<<" permanent dipole (au) "<<response.dipoleAu.norm()
           <<"\nC6 (au) dispersion "<<rates.self.dispersion<<", induction "<<rates.self.induction
           <<", orientation "<<rates.self.orientation<<"\nCapture HWHM (cm^-1/atm) "<<rates.capture<<'\n';
        auto mixed=MolecularGasLines(rotor,m.massesU.sum(),rates,true);
        std::vector<std::pair<double,double>> sorted;
        size_t positive=0,negative=0;
        double lo=1.e30,hi=0.,weighted=0.;
        for(const auto& l:mixed) {
            sorted.emplace_back(l.wavenumberCm,l.strengthKmPerMol);
            positive+=l.transferFromPrevious>0.;
            negative+=l.transferFromPrevious<0.;
            lo=(std::min)(lo,l.selfHwhmCmPerAtm);
            hi=(std::max)(hi,l.selfHwhmCmPerAtm);
            weighted+=l.strengthKmPerMol*l.selfHwhmCmPerAtm;
        }
        std::sort(sorted.begin(),sorted.end());
        if(sorted!=reference || !(positive+negative) || !(lo>=rates.capture && std::isfinite(weighted)))
            throw std::runtime_error("Failed molecular mixing line or width check.");
        log<<"All-line HWHM (cm^-1/atm) min "<<lo<<", strength-weighted mean "<<weighted/area<<", max "<<hi
           <<"\nMixing links "<<positive+negative<<", positive "<<positive<<", negative "<<negative
           <<"\nMixed line centers and strengths preserved exactly after reordering\n";
        p.lorentzHwhmCmPerAtm=rates.capture;
        if(correlated || !variant) {
            auto lines=MolecularGasLines(rotor,m.massesU.sum(),rates,false);
            traces[correlated ? 2*variant : 1]=SampleInfrared(lines,x,p);
            if(!correlated) {
                for(auto& l:lines) l.selfHwhmCmPerAtm=-1.;
                traces[0]=SampleInfrared(lines,x,p);
            }
        }
        traces[correlated ? 2*variant+1 : 2+variant]=SampleInfrared(mixed,x,p);
    }
    if(verify) checkProperty(raw.job,d,small,x,traces);
    std::ofstream out(dest/(name+".csv"));
    out.exceptions(std::ios::failbit|std::ios::badbit);
    out<<(correlated ? "cm_inv,T_mp2_state,T_mp2_mixed,T_composite_state,T_composite_mixed\n"
                     : "cm_inv,T_capture,T_state,T_mixed,T_mixed_composite_mu\n")<<std::setprecision(17);
    for(size_t i=0;i<x.size();++i) {
        out<<1200+i;
        for(const auto& trace:traces) {
            const double t=std::exp(-std::numbers::ln10*trace.at(i));
            if(!(t>=0. && t<=1.)) throw std::runtime_error("Invalid detector transmission.");
            out<<','<<t;
        }
        out<<'\n';
    }
}
}
int main(int argc,char** argv) try {
    const std::string command=argc>1 ? argv[1] : "";
    const bool verify=command=="correlated" && argc>6 && std::string(argv[argc-1])=="--check-property";
    const int count=argc-int(verify);
    const bool replay=command=="origins" || command=="spectra" || command=="coupled" ||
                      command=="rotation" || command=="generalized" || command=="herman-wallis" ||
                      command=="coupled-top" || command=="isotopes";
    if(!((argc==5 && (command=="optimize" || replay)) ||
         (argc==6 && (command=="mp2" || command=="delta" || command=="herman-wallis" ||
                      command=="coupled-top" || command=="isotopes")) ||
         ((count==6 || count==7) && command=="correlated")))
        throw std::invalid_argument("Usage: hartreefock_h2o optimize basis.nw output.csv jobs\n"
            "       hartreefock_h2o mp2|delta basis.nw optimization.csv jobs output-prefix\n"
            "       hartreefock_h2o origins|spectra|coupled|rotation|generalized basis.nw fields-dir output-dir\n"
            "       hartreefock_h2o herman-wallis basis.nw fields-dir output-dir [basis-quanta]\n"
            "       hartreefock_h2o coupled-top|isotopes basis.nw fields-dir output-dir [coupled-states]\n"
            "       hartreefock_h2o correlated basis.nw correction.nw fields-dir output-dir [jobs] [--check-property]");
    Chemistry::Basis basis;
    basis.Load(argv[2]);
    SurfaceSpec s;
    std::istringstream input("3\nwater\nO 0 0 0\nH 1.4 1.1 0\nH -1.4 1.1 0\n");
    s.molecule=ReadXYZ(input,basis,GeometryUnit::Bohr);
    s.molecule.spherical=true;
    s.method=PostHFMethod::MP2;
    if(replay) {
        std::filesystem::create_directories(argv[4]);
        if(command=="origins") origins(s,argv[3],argv[4]);
        else if(command=="herman-wallis") hermanWallis(s,argv[3],argv[4],argc==6 ? std::stoi(argv[5]) : 10);
        else if(command=="coupled-top") coupledTop(s,argv[3],argv[4],argc==6 ? std::stoi(argv[5]) : CoupledRotation{}.states);
        else if(command=="isotopes") waterIsotopes(s,argv[3],argv[4],argc==6 ? std::stoi(argv[5]) : CoupledRotation{}.states);
        else if(command=="coupled") coupled(s,argv[3],argv[4]);
        else if(command=="rotation") rotationAudit(s,argv[3],argv[4]);
        else if(command=="generalized") generalized(s,argv[2],argv[3],argv[4]);
        else spectra(s,argv[3],argv[4]);
        return 0;
    }
    s.jobs=command=="correlated" ? (count==7 ? std::stoi(argv[6]) : 0) : std::stoi(argv[4]);
    s.progress=[](const std::string& stage,size_t done,size_t count) {
        std::cerr<<stage<<" "<<done<<"/"<<count<<"\n";
    };
    std::cerr<<s.molecule.CountNumberOfContractedGaussians()<<" spherical AOs\n";
    if(command=="correlated") {
        if(std::string(argv[3]).empty() || s.jobs<0)
            throw std::invalid_argument("Provide a correction basis and a nonnegative job count.");
        std::filesystem::create_directories(argv[5]);
        generalized(s,argv[2],argv[4],argv[5],argv[3],verify);
        return 0;
    }
    if(command!="optimize") {
        std::ifstream in(argv[3]);
        std::string line,last;
        while(std::getline(in,line)) if(!line.empty()) last=line;
        std::replace(last.begin(),last.end(),',',' ');
        int step;
        water::Geometry g;
        if(!(std::istringstream(last)>>step>>g.x>>g.y)) throw std::runtime_error("Missing optimized geometry.");
        const std::string prefix=argv[5];
        std::ofstream trace(prefix+"-points.csv");
        trace.exceptions(std::ios::failbit|std::ios::badbit);
        water::Grid fine;
        const auto grid=water::sample(s,g,std::filesystem::path(argv[2]).filename().string(),
                                     command=="delta",nullptr,&fine,&trace);
        std::ofstream out(prefix+".field"),check(prefix+"-fine.field");
        water::save(grid,out);
        water::save(fine,check);
        return 0;
    }
    std::ofstream out(argv[3]);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    const auto g=water::optimize(s,{1.4,1.1},nullptr,&out);
    std::cout<<std::setprecision(12)<<"O-H "<<g.bond()<<" A, H-O-H "<<g.angle()<<" deg\n";
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
