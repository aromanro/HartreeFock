// No measured band positions, strengths or experimental trace enter this client.
#include "CO2Field.h"
#include "Quadrupole.h"
#include "Bend.h"
#include "CO2Collisions.h"
#include "CoupledLinear.h"
#include "GeneralCollision.h"
#include "SphericalCheck.h"
#include "DirectTDHF.h"
#include "InfraredMeasurement.h"
#include "IsotopicField.h"
#include "LinearRovibrational.h"
#include "PropertyJob.h"
#include <algorithm>
#include <array>
#include <filesystem>
#include <fstream>
#include <future>
#include <numbers>
#include <numeric>
#include <sstream>
#include <string_view>

namespace {
using namespace HartreeFock;
using namespace co2;

bool spherical=false;
bool jWidths=false,mixing=false;
double correctionStep=CO2::step;

std::string basisLabel(const std::string& path) {
    return (spherical ? "spherical " : "")+std::filesystem::path(path).filename().string();
}

const char* usage =
    "Electronic jobs default to --cartesian. Append --spherical for pure shells, --probe-step Q for the CC grid.\n"
    "Saved spectra use the fields' convention. An angular flag checks it without converting the fields.\n"
    "hartreefock_co2 optimize basis.nw output.csv [jobs]\n"
    "hartreefock_co2 quadrupole basis.nw minimum.field output.csv --spherical\n"
    "hartreefock_co2 bend mp2.field delta.field output-prefix\n"
    "Append --j-widths or --mixing (includes J-dependent widths) to spectrum or preset. Pure CO2 by default.\n"
    "hartreefock_co2 preset basis.nw mp2.field delta.field output.csv [lo_cm hi_cm] [--moment-correction basis.nw] [--coupled] --spherical\n"
    "hartreefock_co2 mp2|delta|dipole basis.nw output.field [jobs]\n"
    "hartreefock_co2 harmonic basis.nw mp2.field output-prefix [jobs]\n"
    "hartreefock_co2 full basis.nw minimum.field output-prefix [jobs]\n"
    "hartreefock_co2 correction basis.nw minimum.field output-prefix [jobs]\n"
    "hartreefock_co2 probe basis.nw minimum.field output.csv index\n"
    "hartreefock_co2 spherical-point basis.nw output.csv radius_bohr bend sym asym\n"
    "hartreefock_co2 assemble basis.nw minimum.field output-prefix\n"
    "hartreefock_co2 check-field basis.nw minimum.field output.csv [jobs]\n"
    "hartreefock_co2 diagnose mp2.field output-prefix [delta.field|-]\n"
    "hartreefock_co2 origins mp2.field output.csv [delta.field|- [cutoff]]\n"
    "hartreefock_co2 dispersion basis.nw mp2.field output.csv\n"
    "hartreefock_co2 spectrum mp2.field output-prefix [delta.field|- [T_K FWHM_cm [atm HWHM_cm_per_atm mol_per_cm2]]]\n"
    "    [--grid samples.txt] [--mesh-step max_step_cm] [--thin] [--branches] [--coupled states [--no-coriolis]]\n"
    "--coupled resolves rotation and vibration together in a contracted VCI basis.\n"
    "--branches writes separate P/Q/R monochromatic absorbances at nonzero column, FWHM=0.\n"
    "    [--nitrogen mole_fraction B_cm abs_theta_au cross_C6_au] [--j-widths | --mixing]\n"
    "For nitrogen use total pressure, CO2 column, and --j-widths or --mixing.\n"
    "Alternatively use --molecular response-dir-or-table [--n2-fraction x] [--mp2-moments abs_Q_CO2 abs_Q_N2]\n"
    "with the spherical grids. Append --j-widths or --mixing for resolved rates, omit both for capture.\n"
    "Grid: one wavenumber in cm^-1 per line, optional cm_inv header. "
    "--thin adds linearized absorbance for a positive CO2 column.";

double number(const std::string& value) {
    std::size_t parsed=0;
    const double x=std::stod(value,&parsed);
    if(parsed!=value.size() || !std::isfinite(x) || x<0.) throw std::invalid_argument("Invalid number: "+value);
    return x;
}

// Only detector coordinates enter the model. The absorption measurements
// stay in the comparison program, including on an irregular or descending grid.
std::vector<double> detectorGrid(const std::optional<std::string>& path) {
    std::vector<double> grid;
    if(!path) {
        for(int i=0;i<880;++i) grid.push_back(450.+4*i);
        return grid;
    }
    std::ifstream in(*path);
    if(!in) throw std::invalid_argument("Cannot open detector grid "+*path);
    std::string line;
    int lineNumber=0;
    bool headerAllowed=true;
    while(std::getline(in,line)) {
        if(++lineNumber==1 && line.starts_with("\xef\xbb\xbf")) line.erase(0,3);
        std::istringstream row(line);
        std::string value,extra;
        if(!(row>>value)) continue;
        if(row>>extra) throw std::invalid_argument("Expected only one wavenumber on grid line "+std::to_string(lineNumber));
        const bool header=headerAllowed && value=="cm_inv";
        headerAllowed=false;
        if(!header) grid.push_back(number(value));
    }
    if(!in.eof() || grid.empty()) throw std::invalid_argument("Empty or unreadable detector grid "+*path);
    return grid;
}

// A geometry file carries no inherited force or dipole constants. Accept
// previously saved complete fields for backwards compatibility.
Grid minimum(const std::string& path) {
    std::ifstream input(path);
    std::string header,name,extra;
    if(!(input>>header) || header!="CO2-minimum-v1") return loadGrid(path,false);
    double r;
    if(!(input>>std::quoted(name)>>r) || !std::isfinite(r) || !(r>0.) || input>>extra)
        throw std::invalid_argument("Invalid equilibrium geometry in "+path);
    return {r,CO2::Coeff::Zero(),name};
}

void calculate(const std::string& method,const std::string& basisPath,const std::string& path,int jobs) {
    if(jobs<1 || jobs>14) throw std::invalid_argument("Choose 1 to 14 concurrent geometries.");
    Chemistry::Basis basis;
    basis.Load(basisPath);
    CO2 model(basis,spherical);
    model.probeStep=correctionStep;
    model.jobs=jobs;
    const bool correction=method!="mp2";
    if(correction) model.radius=1.18/Bohr; // grid origin, relaxed by combine()
    else model.optimize();
    const auto name=basisLabel(basisPath);
    std::optional<Grid> energy;
    if(method=="dipole") {
        energy=loadGrid(path,true);
        if(name!=energy->basis || std::abs(energy->radius-model.radius)>1.e-10)
            throw std::invalid_argument("Dipole correction requires matching energy basis and radius.");
    }
    CO2::Coeff t;
    if(correction) t=model.correction(energy.has_value());
    else {
        const auto coarse=model.sample(3.);
        const auto fine=model.sample(1.5);
        t=CO2::extrapolate(coarse,fine);
        t[22]=0.; // stationary by construction
    }
    if(energy) {
        // The second pass updates the saved correction, replacing only its
        // ten dipole terms. Field-independent energies are unchanged.
        for(int i:{7,16}) energy->t.segment<5>(i)=t.segment<5>(i);
        writeGrid(path,"delta-mu",*energy);
    } else writeGrid(path,method,{model.radius,t,name});
}

std::ofstream csv(const std::string& path,const char* columns) {
    std::ofstream out(path);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<std::setprecision(13)<<columns<<'\n';
    return out;
}

const char* probeHeader() {
    // Keep legacy Cartesian files readable and prevent a resumed assembly
    // from silently switching representations at the same expansion center.
    return spherical ? "r_bohr,bend,sym,asym,field_x,field_z,spherical_delta_hartree"
                     : "r_bohr,bend,sym,asym,field_x,field_z,delta_hartree";
}

// Probes run in separate processes must be concatenated in index order.
// Check every displacement, field direction, sign and expansion center.
CO2::Corrections readProbes(const CO2& model,const std::string& path) {
    std::ifstream in(path);
    std::string line;
    if(!std::getline(in,line) || line!=probeHeader())
        throw std::invalid_argument("Check probe header and spherical/Cartesian setting.");
    CO2::Corrections values;
    for(bool dipole:{false,true}) for(const auto& key:CO2::probes(dipole)) {
        if(!std::getline(in,line)) throw std::invalid_argument("Missing correction probe.");
        std::istringstream row(line);
        double x;
        char delimiter;
        for(double expected:model.probeCoordinates(key))
            if(!(row>>x>>delimiter) || x!=expected || delimiter!=',')
                throw std::invalid_argument("Incorrect correction grid or probe order.");
        if(!(row>>x) || !std::isfinite(x) || row>>delimiter)
            throw std::invalid_argument("Invalid probe energy.");
        values.emplace(key,x);
    }
    if(in>>line) throw std::invalid_argument("Extra correction probe.");
    return values;
}

// Evaluate the energy and electrical corrections on the same grid about
// the supplied MP2 minimum. Only the radius is taken from the input field.
void correction(const std::string& path,const Grid& base,const std::string& prefix,int jobs,bool assemble=false) {
    Chemistry::Basis basis;
    basis.Load(path);
    CO2 model(basis,spherical);
    model.probeStep=correctionStep;
    model.radius=base.radius;
    model.jobs=jobs;
    const auto name=basisLabel(path);
    const auto probePath=prefix+"-probes.csv";
    CO2::Corrections saved;
    std::ofstream probes;
    if(assemble) saved=readProbes(model,probePath);
    else probes=csv(probePath,probeHeader());
    auto sample=[&](bool dipole,CO2::Coeff* fine) {
        return assemble ? model.fromProbes(saved,dipole,fine) : model.correction(dipole,&probes,fine);
    };
    CO2::Coeff fine,fineMu;
    auto t=sample(false,&fine);
    writeGrid(prefix+"-energy.field","delta",{model.radius,t,name});
    const auto mu=sample(true,&fineMu);
    for(int i:{7,16}) {
        t.segment<5>(i)=mu.segment<5>(i);
        fine.segment<5>(i)=fineMu.segment<5>(i);
    }
    writeGrid(prefix+"-fine.field","delta-mu",{model.radius,fine,name});
    writeGrid(prefix+".field","delta-mu",{model.radius,t,name});
}

// Test both allowed dipole components at a mixed, off-axis displacement.
// Direct numerical differentiation here is independent of the MP2 response.
void checkField(const std::string& path,const Grid& base,const std::string& output,int jobs) {
    Chemistry::Basis basis;
    basis.Load(path);
    CO2 model(basis,spherical);
    model.probeStep=correctionStep;
    model.radius=base.radius;
    constexpr double q=4.*CO2::step, h=CO2::fieldStep;
    const auto x=model.position(q,0.,q);
    auto probes=csv(output,"r_bohr,bend,sym,asym,field_x,field_z,energy_hartree");
    probes<<std::setprecision(17);
    constexpr double fields[]={-2*h,-h,h,2*h};
    double e[8];
    for(int start=0;start<8;start+=jobs) {
        std::vector<std::future<double>> work;
        for(int i=start;i<(std::min)(8,start+jobs);++i)
            work.push_back(std::async(std::launch::async,[&,i]{
                return model.fieldEnergy(x,i/4+1,fields[i%4],false);
            }));
        for(int k=0;k<int(work.size());++k) {
            const int i=start+k;
            e[i]=work[k].get();
            probes<<base.radius<<','<<q<<",0,"<<q<<','<<(i<4 ? fields[i%4] : 0.)
                  <<','<<(i>=4 ? fields[i%4] : 0.)<<','<<e[i]<<std::endl;
        }
    }
    for(int i:{0,4}) {
        const double fine=(e[i+1]-e[i+2])/(2*h),coarse=(e[i]-e[i+3])/(4*h);
        std::cerr<<(i ? "mu_z " : "mu_x ")<<(4*fine-coarse)/3<<" au\n";
    }
}

// Recompute every derivative at a previously optimized radius. Keep the
// three nested grids so even the mixed derivatives can be checked against
// an independent step size, without tying the choice to the spectrum.
void fullField(const std::string& path,const Grid& base,const std::string& prefix,int jobs) {
    Chemistry::Basis basis;
    basis.Load(path);
    CO2 model(basis,spherical);
    model.probeStep=correctionStep;
    model.radius=base.radius;
    const auto name=basisLabel(path);
    constexpr double h=CO2::step;
    using Key=std::array<int,3>;
    std::map<Key,Sample> samples;
    std::vector<Key> keys;
    for(int stride:{4,2,1}) for(const auto& g:CO2::grid) {
        const Key key={stride*g[0],stride*g[1],stride*g[2]};
        if(samples.emplace(key,Sample::Zero()).second) keys.push_back(key);
    }
    // Two further bends test the range of the local potential. Neither is
    // part of any finite difference. Save their energies alongside the grid.
    const int count=int(keys.size());
    keys.push_back({12,0,0});
    keys.push_back({20,0,0});
    auto probes=csv(prefix+"-points.csv","r_bohr,bend,sym,asym,energy_hartree,mu_x_au,mu_z_au");
    probes<<std::setprecision(17);
    for(int start=0;start<int(keys.size());start+=jobs) {
        std::vector<std::future<Sample>> work;
        for(int i=start;i<(std::min)(int(keys.size()),start+jobs);++i)
            work.push_back(std::async(std::launch::async,[&,i]{
                const auto [b,s,a]=keys[i];
                return model.eval(h*b,h*s,h*a,i<count);
            }));
        for(int k=0;k<int(work.size());++k) {
            const int i=start+k;
            const auto [b,s,a]=keys[i];
            const auto v=work[k].get();
            if(!v.allFinite()) throw std::runtime_error("Nonfinite MP2 sample.");
            probes<<base.radius<<','<<h*b<<','<<h*s<<','<<h*a<<','<<v[0]<<',';
            if(i<count) {
                samples.at(keys[i])=v;
                probes<<v[1]<<','<<v[2];
            } else probes<<',';
            probes<<std::endl;
        }
        std::cerr<<start+work.size()<<"/"<<keys.size()<<" MP2 geometries\n";
    }
    const auto coefficients=[&](int stride) {
        std::array<Sample,14> p;
        for(int i=0;i<14;++i) {
            const auto& g=CO2::grid[i];
            p[i]=samples.at({stride*g[0],stride*g[1],stride*g[2]});
        }
        return CO2::derivatives(stride*h,p);
    };
    const auto mid=coefficients(2);
    auto primary=CO2::extrapolate(coefficients(4),mid);
    auto fine=CO2::extrapolate(mid,coefficients(1));
    const double grad=primary[22]/(2*model.D(8,2));
    std::cerr<<"Gradient per O "<<grad<<"   harmonic "<<model.field(primary).frequenciesCm.transpose()<<'\n';
    if(!(std::abs(grad)<2.e-7)) throw std::runtime_error("Supplied geometry is not the MP2 minimum.");
    primary[22]=fine[22]=0.;
    writeGrid(prefix+"-fine.field","mp2",{base.radius,fine,name});
    writeGrid(prefix+".field","mp2",{base.radius,primary,name});
}

// Linear O-C-O has three independent curvatures. The two bends are
// degenerate, and the energy is even separately in bend and axial asymmetry.
// Collect energies only. The smaller-basis field supplies higher derivatives
// in the same mass-weighted displacements about its own minimum.
void harmonic(const std::string& path,const Grid& base,const std::string& prefix,int jobs) {
    base.requireConvention(spherical);
    Chemistry::Basis basis;
    basis.Load(path);
    CO2 model(basis,spherical);
    model.probeStep=correctionStep;
    const auto name=basisLabel(path);
    auto points=csv(prefix+"-points.csv","iteration,r_bohr,bend,sym,asym,energy_hartree");
    points<<std::setprecision(17);
    // Extrapolate at 3, 6, 12 and repeat with half the displacement.
    constexpr double h=CO2::step;
    using Key=std::array<int,3>;
    std::map<Key,double> e;
    for(int it=0;it<10;++it) {
        e.clear();
        const auto batch=[&](const std::vector<Key>& keys) {
            std::cerr<<"R "<<model.radius*Bohr<<" A   "<<keys.size()<<" MP2 energies with "<<name<<'\n';
            for(int start=0;start<int(keys.size());start+=jobs) {
                std::vector<std::future<double>> work;
                for(int k=start;k<(std::min)(start+jobs,int(keys.size()));++k) {
                    work.push_back(std::async(std::launch::async,[&,k]{
                        auto [b,s,a]=keys[k];
                        return model.eval(h*b,h*s,h*a,false)[0];
                    }));
                }
                for(int i=0;i<int(work.size());++i) {
                    const auto key=keys[start+i];
                    auto [b,s,a]=key;
                    const double energy=work[i].get();
                    e.emplace(key,energy);
                    points<<it<<','<<model.radius<<','<<h*b<<','<<h*s<<','<<h*a<<','<<energy<<std::endl;
                }
            }
        };
        batch({{0,0,0},{0,2,0},{0,-2,0},{0,4,0},{0,-4,0}});
        const double zero=e.at({0,0,0});
        const auto sym=[&](int i){return e.at({0,i,0})-zero;};
        const auto gradient=[&](int n) {
            return (8*(sym(n)-sym(-n))-(sym(2*n)-sym(-2*n)))/(12*n*h);
        };
        const auto quadratic=[&](int mode,int n) {
            const auto displacement=[&](int j) {
                if(mode==0) return .5*(sym(j)+sym(-j));
                return e.at(mode==3 ? Key{j,0,0} : Key{0,0,j})-zero;
            };
            return (16*displacement(n)-displacement(2*n))/(12*n*n*h*h);
        };
        const double grad=gradient(2),ds=model.D(8,2),k=2*quadratic(0,2);
        if(!(k>0.)) throw std::runtime_error("Unstable symmetric stretch.");
        std::cerr<<"E "<<zero<<"   gradient per O "<<grad/(2*ds)<<'\n';
        if(std::abs(grad/(2*ds))>=1.e-7) {
            model.radius-=ds*grad/k;
            continue;
        }
        batch({{0,8,0},{0,-8,0},{2,0,0},{4,0,0},{8,0,0},{0,0,2},{0,0,4},{0,0,8},
               {0,1,0},{0,-1,0},{1,0,0},{0,0,1}});
        const double finalGrad=(16*grad-gradient(4))/(15*2*ds);
        if(!(std::abs(finalGrad)<2.e-7)) throw std::runtime_error("Large extrapolated MP2 gradient.");
        Grid result{model.radius,base.t,"harmonic "+name+" / higher orders and dipole "+base.basis};
        result.t[22]=0.;
        for(int i:{0,3,12}) result.t[i]=(16*quadratic(i,1)-quadratic(i,2))/15;
        writeGrid(prefix+"-fine.field","hybrid",result);
        std::cerr<<"Half-step harmonic "<<model.field(result.t).frequenciesCm.transpose()<<'\n';
        for(int i:{0,3,12}) result.t[i]=(16*quadratic(i,2)-quadratic(i,4))/15;
        const auto field=model.field(result.t);
        std::cerr<<"Extrapolated gradient per O "<<finalGrad<<"   harmonic "<<field.frequenciesCm.transpose()<<'\n';
        writeGrid(prefix+".field","hybrid",result);
        return;
    }
    throw std::runtime_error("MP2 bond search failed to converge.");
}

// Orientation-averaged electronic C6 for two independent CO2 molecules.
// The saved MP2 field supplies only the equilibrium geometry. TDHF uses
// the complete singlet excitation space of a fresh closed-shell reference.
void dispersion(const std::string& basisPath,const Grid& base,const std::string& path) {
    Chemistry::Basis basis;
    basis.Load(basisPath);
    CO2 model(basis,spherical);
    model.probeStep=correctionStep;
    model.radius=base.radius;
    auto molecule=MoleculeAt(model.s,model.position(0,0,0));
    RestrictedHartreeFock hf(500);
    hf.UseDIIS=true;
    hf.normalIterAfterDIIS=0;
    hf.alpha=.5;
    hf.initGuess=.75;
    hf.useOrthonormalBasis=true;
    hf.integralsRepository.SetUseLotsOfMemory(true);
    hf.Init(&molecule);
    if(!std::isfinite(hf.CalculateStable()) || !hf.converged)
        throw std::runtime_error("RHF failed to converge for dispersion.");

    // Casimir-Polder: (3/pi) integral_0^infty [Tr alpha(iu)/3]^2 du.
    // With u=tan(theta), midpoint quadrature covers the entire half-line.
    const Spectral::DirectTDHF response(hf);
    const auto stat=response.evaluate();
    const double alpha=stat.isotropic().real();
    const auto quadrature=[&](int count) {
        double sum=0.;
        for(int i=0;i<count;++i) {
            const double u=std::tan((i+.5)*std::numbers::pi/(2.*count));
            const double a=response.evaluate(0.,u).isotropic().real();
            sum+=a*a*(1.+u*u);
        }
        return 1.5*sum/count;
    };
    const double coarse=quadrature(256),c6=quadrature(512);

    // Independently integrate the full TDHF state sum analytically.
    // alpha(iu)=sum_i f_i/(E_i^2+u^2); each pair then contributes
    // 3 f_i f_j / [2 E_i E_j (E_i+E_j)], including diagonal pairs.
    const auto spectrum=PostHFSpectrum(hf,PostHFMethod::TDHF,{});
    const auto& lines=spectrum.transitions;
    const auto occupied=hf.nrOccupiedLevels;
    if(lines.size()!=occupied*(hf.numberOfOrbitals-occupied))
        throw std::runtime_error("Incomplete singlet TDHF spectrum for dispersion.");
    double sum=0.,alphaSum=0.,c6Sum=0.;
    for(const auto& i:lines) {
        const double fi=i.getOscillatorStrength();
        sum+=fi;
        alphaSum+=fi/(i.energy*i.energy);
        for(const auto& j:lines)
            c6Sum+=1.5*fi*j.getOscillatorStrength()/(i.energy*j.energy*(i.energy+j.energy));
    }
    if(!(c6>0. && alpha>0. && std::abs(coarse-c6)<1.e-8*c6 &&
         std::abs(c6Sum-c6)<1.e-8*c6 && std::abs(alphaSum-alpha)<1.e-8*alpha))
        throw std::runtime_error("TDHF dispersion quadrature and singlet state sums disagree.");
    const double parallel=stat.alpha(2,2).real();
    const double perpendicular=.5*(stat.alpha(0,0)+stat.alpha(1,1)).real();
    auto out=csv(path,"r_A,alpha_au,c6_au,alpha_parallel_au,alpha_perpendicular_au,c6_256_au,"
                      "alpha_sum_au,c6_sum_au,singlet_states,oscillator_sum");
    out<<std::setprecision(17)<<model.radius*Bohr<<','<<alpha<<','<<c6<<','<<parallel<<','<<perpendicular
       <<','<<coarse<<','<<alphaSum<<','<<c6Sum<<','<<lines.size()<<','<<sum<<'\n';
}

AnharmonicOptions options(int basis,int lower,int upper) {
    AnharmonicOptions o;
    o.method=AnharmonicMethod::VCI;
    o.basisQuanta=basis;
    o.populatedQuanta=lower;
    o.maxQuanta=upper;
    return o;
}

// Exercise the exact property-job and display path used by the desktop preset.
// The comparison script independently convolves the fine transmission mesh.
void preset(const std::string& path,const char* base,const char* correction,const char* output,double lo,double hi,
            const char* momentBasis,bool coupled) {
    Chemistry::Basis basis;
    basis.Load(path);
    PropertyJob job;
    job.surface=CO2(basis,spherical).s;
    job.task=PropertyTask::AnharmonicIR;
    auto& grid=job.co2Grid.emplace();
    grid.fieldPath=base;
    grid.correctionPath=correction;
    PropertyDisplay display;
    display.infrared=CO2CellPreset();
    auto& cell=display.infrared;
    if(momentBasis) {
        // Use the same Auto moment selection as the dialog with a saved
        // optical correction. A saved force field has no quadrupole data.
        job.molecularCollisions=true;
        job.momentCorrection.emplace().Load(momentBasis);
        job.momentCorrectionName=momentBasis;
        cell.co2Grid=cell.molecularWidths=true;
        cell.co2SelfWidth=false;
        cell.molecularStateWidths=jWidths;
        cell.molecularLineMixing=mixing;
    } else {
        cell.co2StateWidths=jWidths;
        cell.co2LineMixing=mixing;
    }
    display.resolveRotation=true;
    display.coupled.enabled=coupled; // auto state count as in the dialog
    display.anharmonic=options(8,3,6);
    if(!(lo>=0. && hi>lo)) throw std::invalid_argument("Check preset wavenumber range.");
    display.rangeEV=Spectral::SpectrumRange{lo,hi}.toEV(Spectral::SpectrumUnit::InverseCentimeter);
    const auto data=CalculateProperties(job);
    if(momentBasis && (!data.molecularParameters ||
       data.molecularParameters->momentMethod!=CollisionMomentMethod::Composite))
        throw std::runtime_error("Auto did not select the CCSD(T) moment correction.");
    const auto result=PresentProperties(data,display);
    if(result.plot.points.empty() || result.ordinate!="Absorbed fraction")
        throw std::runtime_error("Missing CO2 gas-cell absorption in the desktop preset.");
    auto out=csv(output,"cm_inv,absorbed");
    for(const auto& [x,y]:result.plot.points) out<<x<<','<<y<<'\n';
}

// Cold assignments are independent of any reference frequencies. Combine
// degenerate bend components and retain both bright combination partners.
using Bands=std::vector<std::pair<double,double>>;
template<class Write>
Bands assignOrigins(const IsotopicField& model,int basis,Write write) {
    auto settings=options(basis,0,3);
    // At higher cutoffs solve only the low-lying levels for this assignment.
    if(basis>8) settings.maxStates=80;
    const auto cold=AnharmonicInfrared(model.field,settings);
    const auto& c=cold.coefficients;
    double area=0.,weighted=0.;
    Bands control;
    const auto row=[&](int x,int y,int sym,int asym) {
        const Eigen::RowVector4i quanta(x,y,sym,asym);
        for(int i=0;i<c.rows();++i)
            if(cold.basis.row(i)==quanta) return i;
        throw std::runtime_error("Incomplete basis for CO2 assignments.");
    };
    const int bx=row(1,0,0,0),by=row(0,1,0,0),stretch=row(0,0,0,1);
    std::vector<double> intensity(c.cols(),0.);
    for(const auto& t:cold.lines) {
        const auto v=c.col(t.upper);
        const double w=t.weight*IRKmPerMolFactor;
        intensity[t.upper]+=w;
        if(v[bx]*v[bx]+v[by]*v[by]>.5) {
            area+=w;
            weighted+=w*t.wavenumberCm;
        } else if(v[stretch]*v[stretch]>.5) {
            write("asym",t.wavenumberCm,w);
            control.emplace_back(t.wavenumberCm,w);
        }
    }
    if(!(area>0.) || control.size()!=1) throw std::runtime_error("Unassigned fundamental.");
    write("bend",weighted/area,area);
    control.insert(control.begin(),std::make_pair(weighted/area,area));
    // Project on the whole Fermi subspace. The radial bending overtone
    // (|20> + |02>)/sqrt(2) has l=0. Its l=2 partners are excluded even
    // for unequal ends. A weak dipole does not invalidate an assignment.
    for(int a:{0,1}) {
        const int x=row(2,0,0,a),y=row(0,2,0,a),s=row(0,0,1,a);
        std::vector<int> pair;
        for(int i=1;i<c.cols();++i) {
            const double b=c(x,i)+c(y,i);
            if(c(s,i)*c(s,i)+.5*b*b>.5) pair.push_back(i);
        }
        if(pair.size()!=2) throw std::runtime_error("Ambiguous Fermi pair assignment.");
        for(int i:pair) {
            const double gap=cold.levels[i].energyCm-cold.levels[0].energyCm;
            const bool first=i==pair.front();
            write(a ? (first?"low":"high") : (first?"dyad1":"dyad2"),gap,intensity[i]);
            if(a) control.emplace_back(gap,intensity[i]);
        }
    }
    return control;
}

Bands origins(const IsotopicField& model,const char* species,int basis,std::ostream& out) {
    return assignOrigins(model,basis,[&](const char* band,double wn,double strength) {
        out<<species<<','<<basis<<','<<band<<','<<wn<<','<<strength<<'\n';
    });
}

// Differentiate about this model's own equilibrium. The radial quadratic
// term t[3]*(Qx^2+Qy^2) and the corresponding bend curvature have the same
// fractional change. Symmetry fixes the four mass-weighted directions.
void diagnose(const Grid& base,const Grid* delta,const std::string& prefix) {
    CO2 molecule;
    molecule.radius=base.radius;
    const auto reference=delta ? molecule.combine(base.t,delta->radius,delta->t) : base.t;
    constexpr double step=.001;
    constexpr std::array<std::string_view,6> names{"bend","asym","dyad1","dyad2","low","high"};
    std::array<Eigen::Vector4d,3> frequencies;
    std::array<std::array<double,6>,3> positions{};
    auto modes=csv(prefix+"-harmonic.csv",
        "isotope,r_A,bend_scale,bend_quadratic_au,bend_x_cm,bend_y_cm,sym_cm,asym_cm");
    for(int k=0;k<3;++k) {
        const double scale=1.+(k-1)*step;
        auto t=reference;
        t[3]*=scale;
        // Rebuild every dimensionless tensor and the VCI basis. The
        // higher derivatives in physical Q, masses and geometry are fixed.
        const auto f=molecule.field(t);
        frequencies[k]=f.frequenciesCm;
        modes<<"626,"<<molecule.radius*Bohr<<','<<scale<<','<<t[3];
        for(double w:frequencies[k]) modes<<','<<w;
        modes<<'\n';
        assignOrigins({molecule.m,f},8,[&](std::string_view name,double wn,double) {
            const auto it=std::find(names.begin(),names.end(),name);
            if(it==names.end()) throw std::runtime_error("Unexpected diagnostic assignment.");
            positions[k][it-names.begin()]=wn;
        });
    }

    // Both Fermi pairs mix the radial overtone and symmetric stretch.
    // Compare ordered levels, without assigning either to one pure parent.
    const auto& w=frequencies[1];
    const double lo=(std::min)(2.*w[0],w[2]), hi=(std::max)(2.*w[0],w[2]);
    const double harmonic[]={w[0],w[3],lo,hi,lo+w[3],hi+w[3]};
    const double deltaBend=frequencies[2][0]-frequencies[0][0];
    auto out=csv(prefix+"-bend.csv",
        "isotope,cutoff,band,harmonic_ordered_cm,vci_cm,anharmonic_cm,vci_minus_0p1_pct_cm,vci_plus_0p1_pct_cm,"
        "dvci_cm_per_percent,dvci_per_harmonic_bend");
    for(std::size_t i=0;i<names.size();++i) {
        const double a=positions[0][i], b=positions[1][i], c=positions[2][i];
        if(!(a>0. && b>0. && c>0. && deltaBend>0.)) throw std::runtime_error("Missing diagnostic origin.");
        out<<"626,8,"<<names[i]<<','<<harmonic[i]<<','<<b<<','<<b-harmonic[i]<<','<<a<<','<<c
           <<','<<(c-a)/(200.*step)<<','<<(c-a)/deltaBend<<'\n';
    }
}

// Original four-band contour for a like-for-like comparison.
std::vector<InfraredLine> rigid(const NormalModes& m,const Bands& bands,double kelvin) {
    if(bands.size()!=4) throw std::runtime_error("Expected four cold bands.");
    NormalModes r;
    r.rotor=Rotor::Linear;
    r.rotationalCm=m.rotationalCm;
    std::vector<InfraredLine> lines;
    for(int i=0;i<4;++i) {
        const int axis=i==0 ? 1 : 0;
        r.modes=Eigen::VectorXd::Unit(9,axis);
        r.frequenciesCm=Eigen::VectorXd::Constant(1,bands[i].first);
        r.intensities=Eigen::VectorXd::Constant(1,bands[i].second/IRKmPerMolFactor);
        r.dipoleDerivatives=Eigen::Vector3d::Unit(axis)*std::sqrt(r.intensities[0]);
        // This column reproduces the original angular-only rigid control.
        for(const auto& l:RotationalBands(r,kelvin,nullptr,1.,0.,IRIntensityUnit::KmPerMol,
                {},LinearPolarization::Displacement,RotationalWeight::Angular))
            lines.push_back({l.wavenumberCm,l.weight,m.massesU.sum()});
    }
    return lines;
}

void simulate(const Grid& base,const Grid* delta,const std::string& prefix,const InfraredMeasurement& p,
              const std::vector<double>& grid,bool thin,const std::optional<NitrogenPartner>& nitrogen,double xN2,
              bool branches,const co2_response::Data* response,const std::optional<CoupledRotation>& coupling) {
    CO2 molecule;
    molecule.radius=base.radius;
    const auto t=delta ? molecule.combine(base.t,delta->radius,delta->t) : base.t;
    const auto field=molecule.field(t);
    const auto x=molecule.position(0,0,0);
    std::cerr<<"R = "<<molecule.radius*Bohr<<" A   harmonic = "<<field.frequenciesCm.transpose()<<" cm^-1\n";
    auto bands=csv(prefix+"-bands.csv","isotope,cutoff,band,cm_inv,km_mol");
    auto constants=csv(prefix+"-rotors.csv",
        "isotope,fraction,r_A,B_e,D,q,alpha_bend,alpha_sym,alpha_asym,ground_population,omitted_population,lines,discarded_km_mol");
    auto hot=csv(prefix+"-transitions.csv","isotope,lower,upper,origin_cm,km_mol");
    std::vector<InfraredLine> mixture;
    std::array<std::vector<InfraredLine>,3> split;
    Bands referenceBands;
    // At 296 K the sum over discarded components is checked below.
    constexpr double floor=1.e-10;
    double abundance=0.;
    for(const auto& iso:isotopes) abundance+=iso.fraction;
    for(const auto& iso:isotopes) {
        Eigen::Vector3d masses(molecule.m.massesU[0],iso.carbon,iso.oxygen);
        const bool main=&iso==isotopes;
        auto model=main ? IsotopicField{molecule.m,field} :
            ReweightLinearTriatomic(x,molecule.m,field,masses);
        if(main) origins(model,iso.name,7,bands);
        const auto assigned=origins(model,iso.name,8,bands);
        if(main) referenceBands=assigned;
        const auto warm=AnharmonicInfrared(model.field,options(8,3,6),p.temperatureK);
        if(warm.omittedPopulation>.001)
            throw std::runtime_error("Too much thermal population omitted. Increase VCI cutoffs.");
        double expected=0.;
        for(const auto& line:warm.lines) {
            const double area=line.weight*IRKmPerMolFactor;
            expected+=area;
            if(!coupling && area>=floor)
                hot<<iso.name<<','<<line.lower<<','<<line.upper<<','<<line.wavenumberCm<<','<<area<<'\n';
        }
        const bool same=masses[0]==masses[2];
        const auto lines=coupling
            ? CoupledLinearBands(model.modes,model.field,warm,x,p.temperatureK,same,*coupling)
            : LinearRovibrationalBands(model.modes,model.field,warm,p.temperatureK,same);
        const double fraction=iso.fraction/abundance;
        double retained=0.,discarded=0.;
        Eigen::MatrixXd areas;
        if(coupling) areas.setZero(warm.levels.size(),warm.levels.size());
        for(const auto& line:lines) {
            const double area=line.weight*IRKmPerMolFactor;
            if(!(area>=0. && std::isfinite(area))) throw std::runtime_error("Invalid rotational strength.");
            if(coupling) areas(line.lower,line.upper)+=area;
            if(area<floor) { discarded+=area; continue; }
            retained+=area;
        }
        if(coupling) {
            // J-dependent eigenvectors change absolute strengths. Write their sums
            // next to the original parent gaps, for the optical-depth check.
            expected=areas.sum();
            for(int i=0;i<areas.rows();++i) for(int j=0;j<areas.cols();++j)
                if(areas(i,j)>=floor) hot<<iso.name<<','<<i<<','<<j<<','
                    <<warm.levels[j].energyCm-warm.levels[i].energyCm<<','<<areas(i,j)<<'\n';
        }
        if(!(expected>0.) || std::abs(retained-expected)>1.e-6*expected)
            throw std::runtime_error("Excessive area lost during rotational splitting or pruning.");
        const auto r=LinearRotorConstants(model.modes,model.field);
        std::optional<CO2CollisionRates> rates,foreign;
        std::optional<MolecularCollisionRates> general;
        if(response) {
            int j=-1,l=0;
            if(jWidths) for(const auto& t:lines) if(t.weight*IRKmPerMolFactor>=floor) {
                j=(std::max)({j,t.lowerJ,t.upperJ});
                l=(std::max)({l,t.lowerL,t.upperL});
            }
            general=co2_response::rates(*response,model.modes,p.temperatureK,xN2,j,l);
            if(main && jWidths) {
                const auto finer=co2_response::rates(*response,model.modes,p.temperatureK,xN2,j,l,16);
                auto widths=csv(prefix+"-widths.csv","J,Be_cm,capture,R_width,Q_width,R_width_finer");
                for(int k=0;k<j;++k)
                    widths<<k<<','<<r.equilibriumB<<','<<general->capture<<','<<general->width(k,k+1)<<','
                          <<(k && l ? general->width(k,general->index(k,1)) : 0.)<<','<<finer.width(k,k+1)<<'\n';
            }
        } else if(jWidths) {
            int j=0,l=0;
            for(const auto& t:lines) {
                j=(std::max)({j,t.lowerJ,t.upperJ});
                l=(std::max)({l,t.lowerL,t.upperL});
            }
            const double b=r.equilibriumB-.5*r.alpha.sum();
            rates=CO2SelfCollisions(p.temperatureK,b,j,l);
            if(nitrogen) foreign=CO2NitrogenCollisions(p.temperatureK,b,j,l,*nitrogen);
            auto report=[&](const std::string& suffix,const CO2CollisionRates& model,const CO2CollisionRates& finer) {
                auto widths=csv(prefix+suffix,"J,B0_cm,capture,up,down,R_width,P_width,Q_width,R_transfer,R_width_finer");
                for(int k=0;k<j;++k)
                    widths<<k<<','<<b<<','<<model.capture<<','<<model.rates[0][k].up<<','
                          <<model.rates[0][k].down<<','<<model.width(k,k+1)<<','
                          <<(k ? model.width(k,k-1) : 0.)<<','<<(k && l ? model.width(k,k,0,1) : 0.)<<','
                          <<model.coupling(k,k+1)<<','<<finer.width(k,k+1)<<'\n';
            };
            if(main) {
                report("-widths.csv",*rates,CO2SelfCollisions(p.temperatureK,b,j,l,nullptr,64));
                if(nitrogen) report("-n2-widths.csv",*foreign,CO2NitrogenCollisions(p.temperatureK,b,j,l,*nitrogen,nullptr,64));
            }
        }
        auto append=[&](auto& output,const auto& input) {
            if(general) {
                co2_response::append(output,input,masses.sum(),fraction,floor,*general,mixing);
                return;
            }
            AppendCO2Lines(output,input,masses.sum(),fraction,floor,rates ? &*rates : nullptr,mixing,nullptr,
                           foreign ? &*foreign : nullptr,xN2);
        };
        append(mixture,lines);
        if(branches) {
            // Same-branch transfer means each relaxation block stays intact.
            std::vector<LinearRovibrationalLine> selected;
            for(int dj=-1;dj<=1;++dj) {
                selected.clear();
                for(const auto& line:lines)
                    if(line.upperJ-line.lowerJ==dj && line.weight*IRKmPerMolFactor>=floor)
                        selected.push_back(line);
                append(split[dj+1],selected);
            }
        }
        constants<<iso.name<<','<<fraction<<','<<molecule.radius*Bohr<<','<<r.equilibriumB<<','<<r.distortionD
                 <<','<<r.doublingQ<<','<<r.alpha[0]<<','<<r.alpha[2]<<','<<r.alpha[3]<<','
                 <<warm.levels.front().population<<','<<warm.omittedPopulation<<','<<lines.size()<<','<<discarded<<'\n';
        std::cerr<<iso.name<<"  "<<lines.size()<<" lines  ground population "<<warm.levels.front().population
                 <<"  lost area "<<discarded<<" km/mol\n";
    }
    const auto y=SampleInfrared(mixture,grid,p);
    if(branches) {
        std::array<std::vector<double>,3> a;
        for(int i=0;i<3;++i) a[i]=SampleInfrared(split[i],grid,p);
        auto resolved=csv(prefix+"-branches.csv","cm_inv,A_P,A_Q,A_R");
        for(std::size_t i=0;i<grid.size();++i)
            resolved<<std::setprecision(17)<<grid[i]<<std::setprecision(13)<<','<<a[0][i]<<','<<a[1][i]<<','<<a[2][i]<<'\n';
    }
    const auto control=SampleInfrared(rigid(molecule.m,referenceBands,p.temperatureK),grid,p);
    std::vector<double> linear;
    if(thin) {
        // A zero column returns the convolved intensity density. Convert
        // km to cm and optical depth to decadic absorbance at the actual
        // column. This approximation neglects unresolved saturation.
        auto opticallyThin=p;
        opticallyThin.columnMolPerCm2=0.;
        linear=SampleInfrared(mixture,grid,opticallyThin);
        for(auto& a:linear) {
            a*=1.e5*p.columnMolPerCm2/std::numbers::ln10;
            if(!std::isfinite(a)) throw std::overflow_error("Linearized absorbance overflow.");
        }
    }
    auto curve=csv(prefix+"-spectrum.csv",thin ? "cm_inv,absorbance,rigid_absorbance,thin_absorbance" :
                   p.columnMolPerCm2 ? "cm_inv,absorbance,rigid_absorbance" :
                   "cm_inv,km_mol_per_cm_inv,rigid_km_mol_per_cm_inv");
    for(std::size_t i=0;i<grid.size();++i) {
        curve<<std::setprecision(17)<<grid[i]<<std::setprecision(13)<<','<<y[i]<<','<<control[i];
        if(thin) curve<<','<<linear[i];
        curve<<'\n';
    }
}
}

int main(int argc,char** argv) try {
    std::cerr<<std::setprecision(12);
    if(argc<4) throw std::invalid_argument(usage);
    std::optional<bool> requested;
    while (argc>3) {
        const std::string_view flag=argv[argc-1];
        if (flag=="--j-widths" || flag=="--mixing") {
            jWidths=true;
            mixing|=flag=="--mixing";
            --argc;
        } else if (flag=="--spherical" || flag=="--cartesian") {
            if(requested && *requested!=(flag=="--spherical"))
                throw std::invalid_argument("Choose only one of --spherical and --cartesian.");
            requested=flag=="--spherical";
            --argc;
        } else if (std::string_view(argv[argc-2])=="--probe-step") {
            correctionStep=number(argv[argc-1]);
            if(!(correctionStep>0.)) throw std::invalid_argument("Invalid correction displacement.");
            argc-=2;
        } else break;
    }
    if(argc<4) throw std::invalid_argument(usage);
    spherical=requested.value_or(false);
    const auto archive=[&](const char* path) {
        auto base=loadGrid(path,false);
        if(requested) base.requireConvention(*requested);
        return base;
    };
    const auto savedCorrection=[](const Grid& base,const char* path) -> std::optional<Grid> {
        if(!path || std::string_view(path)=="-") return std::nullopt;
        auto delta=loadGrid(path,true);
        delta.requireConvention(base.spherical());
        return delta;
    };
    const std::string command=argv[1];
    if(jWidths && command!="spectrum" && command!="preset") throw std::invalid_argument(usage);
    if(command=="bend") {
        if(argc!=5) throw std::invalid_argument(usage);
        co2::bendDecomposition(archive(argv[2]),loadGrid(argv[3],true),argv[4]);
        return 0;
    }
    if(command=="preset") {
        const bool coupled=std::string_view(argv[argc-1])=="--coupled";
        if(coupled) --argc;
        const char* momentBasis=nullptr;
        if(argc>=8 && std::string_view(argv[argc-2])=="--moment-correction") {
            momentBasis=argv[argc-1];
            argc-=2;
        }
        if(argc!=6 && argc!=8) throw std::invalid_argument(usage);
        spherical=archive(argv[3]).spherical();
        preset(argv[2],argv[3],argv[4],argv[5],argc==8 ? number(argv[6]) : 1900.,argc==8 ? number(argv[7]) : 6600.,
               momentBasis,coupled);
        return 0;
    }
    if(command=="optimize") {
        if(argc>5) throw std::invalid_argument(usage);
        const double jobs=argc==5 ? number(argv[4]) : 1.;
        if(jobs<1. || jobs>5. || std::floor(jobs)!=jobs) throw std::invalid_argument(usage);
        Chemistry::Basis basis;
        basis.Load(argv[2]);
        CO2 model(basis,spherical);
        model.jobs=int(jobs);
        auto trace=csv(argv[3],"iteration,r_bohr,sym,energy_hartree");
        model.optimize(&trace,false);
        std::ofstream out(std::string(argv[3])+".minimum");
        out<<std::setprecision(17)<<"CO2-minimum-v1 "<<std::quoted(basisLabel(argv[2]))<<'\n'
           <<model.radius<<std::endl;
        if(!out) throw std::runtime_error("Cannot save equilibrium geometry.");
        return 0;
    }
    if(command=="mp2" || command=="delta" || command=="dipole") {
        if(argc>5) throw std::invalid_argument(usage);
        const double jobs=argc==5 ? number(argv[4]) : 1.;
        if(jobs>14. || std::floor(jobs)!=jobs) throw std::invalid_argument(usage);
        calculate(command,argv[2],argv[3],int(jobs));
    } else if(command=="spherical-point") {
        if(argc!=8) throw std::invalid_argument(usage);
        if(requested && !*requested) throw std::invalid_argument("spherical-point always uses pure shells.");
        Chemistry::Basis basis;
        basis.Load(argv[2]);
        CO2 model(basis); // Independent Cartesian-subspace control.
        model.radius=number(argv[4]);
        if(!(model.radius>0)) throw std::invalid_argument("Invalid C-O length.");
        const auto displacement=[](const std::string& value) {
            return value.starts_with('-') ? -number(value.substr(1)) : number(value);
        };
        const double b=displacement(argv[5]),s=displacement(argv[6]),a=displacement(argv[7]);
        const auto v=sphericalMP2(model,b,s,a);
        auto out=csv(argv[3],"r_bohr,bend,sym,asym,ncart,nao,rhf_hartree,mp2_corr_hartree,total_hartree");
        out<<std::setprecision(17)<<model.radius<<','<<b<<','<<s<<','<<a<<','<<v.cartesian
           <<','<<v.spherical<<','<<v.rhf<<','<<v.mp2<<','<<v.total()<<'\n';
    } else if(command=="probe") {
        if(argc!=6) throw std::invalid_argument(usage);
        auto keys=CO2::probes(false);
        const auto mu=CO2::probes(true);
        keys.insert(keys.end(),mu.begin(),mu.end());
        const double index=number(argv[5]);
        if(index>=keys.size() || std::floor(index)!=index)
            throw std::invalid_argument("Choose a zero-based correction probe index.");
        Chemistry::Basis basis;
        basis.Load(argv[2]);
        CO2 model(basis,spherical);
        model.probeStep=correctionStep;
        model.radius=minimum(argv[3]).radius;
        const auto& key=keys[size_t(index)];
        const double value=model.evaluateProbe(key);
        auto out=csv(argv[4],probeHeader());
        model.writeProbe(out,key,value);
    } else if(command=="assemble") {
        if(argc!=5) throw std::invalid_argument(usage);
        correction(argv[2],minimum(argv[3]),argv[4],1,true);
    } else if(command=="correction" || command=="check-field") {
        if(argc!=5 && argc!=6) throw std::invalid_argument(usage);
        const double jobs=argc==6 ? number(argv[5]) : 1.;
        if(jobs<1. || jobs>14. || std::floor(jobs)!=jobs)
            throw std::invalid_argument("Choose 1 to 14 simultaneous energies.");
        if(command=="check-field") checkField(argv[2],minimum(argv[3]),argv[4],int(jobs));
        else correction(argv[2],minimum(argv[3]),argv[4],int(jobs));
    } else if(command=="harmonic" || command=="full") {
        if(argc!=5 && argc!=6) throw std::invalid_argument(usage);
        const double jobs=argc==6 ? number(argv[5]) : 1.;
        if(jobs<1. || jobs>8. || std::floor(jobs)!=jobs)
            throw std::invalid_argument("Choose 1 to 8 simultaneous energies.");
        if(command=="full") fullField(argv[2],minimum(argv[3]),argv[4],int(jobs));
        else harmonic(argv[2],loadGrid(argv[3],false),argv[4],int(jobs));
    } else if(command=="quadrupole") {
        if(argc!=5) throw std::invalid_argument(usage);
        quadrupole(argv[2],spherical,minimum(argv[3]).radius,argv[4]);
    } else if(command=="dispersion") {
        if(argc!=5) throw std::invalid_argument(usage);
        dispersion(argv[2],minimum(argv[3]),argv[4]);
    } else if(command=="diagnose" || command=="origins") {
        if(argc>(command=="diagnose"?5:6)) throw std::invalid_argument(usage);
        const auto base=archive(argv[2]);
        const auto delta=savedCorrection(base,argc>=5 ? argv[4] : nullptr);
        if(command=="diagnose") diagnose(base,delta ? &*delta : nullptr,argv[3]);
        else {
            const double n=argc==6 ? number(argv[5]) : 8.;
            if(n<3 || n>16 || std::floor(n)!=n) throw std::invalid_argument(usage);
            CO2 model;
            model.radius=base.radius;
            const auto t=delta ? model.combine(base.t,delta->radius,delta->t) : base.t;
            const auto field=model.field(t);
            auto out=csv(argv[3],"isotope,cutoff,band,cm_inv,km_mol");
            origins({model.m,field},"626",int(n),out);
        }
    } else if(command=="spectrum") {
        int end=4;
        while(end<argc && !std::string_view(argv[end]).starts_with("--")) ++end;
        if(end!=4 && end!=5 && end!=7 && end!=10) throw std::invalid_argument(usage);
        InfraredMeasurement p;
        p.jobs=0;
        p.progress=[](const std::string& stage,std::size_t done,std::size_t total) {
            if(!done || done==total) std::cerr<<stage<<" "<<done<<"/"<<total<<"\n";
        };
        p.temperatureK=end>=7 ? number(argv[5]) : 296.;
        p.instrumentFwhmCm=end>=7 ? number(argv[6]) : 8.;
        if(end==10) {
            p.pressureAtm=number(argv[7]);
            p.lorentzHwhmCmPerAtm=number(argv[8]);
            p.columnMolPerCm2=number(argv[9]);
        }
        if(!(p.temperatureK>0.)) throw std::invalid_argument("Use a positive gas temperature.");
        std::optional<std::string> gridPath;
        std::optional<NitrogenPartner> nitrogen;
        std::optional<co2_response::Data> response;
        double xN2=0.;
        bool thin=false,branches=false;
        std::optional<CoupledRotation> coupling;
        for(int i=end;i<argc;++i) {
            const std::string_view arg=argv[i];
            if(arg=="--grid" && !gridPath && i+1<argc) gridPath=argv[++i];
            else if(arg=="--coupled" && !coupling && i+1<argc) {
                const double states=number(argv[++i]);
                if(states<2 || states>maxAnharmonicStates || std::floor(states)!=states)
                    throw std::invalid_argument("Check the number of coupled VCI states.");
                coupling.emplace();
                coupling->states=int(states);
                // The electronic geometry remains centrosymmetric for all four isotopes.
                coupling->permanentDipole.setZero();
                coupling->progress=p.progress;
            }
            else if(arg=="--no-coriolis" && coupling && coupling->coriolis) coupling->coriolis=false;
            else if(arg=="--molecular" && !response && !nitrogen && i+1<argc)
                response=co2_response::load(argv[++i]);
            else if(arg=="--n2-fraction" && response && !xN2 && i+1<argc) {
                xN2=number(argv[++i]);
                if(!(xN2>0. && xN2<1.)) throw std::invalid_argument("Check nitrogen fraction.");
            } else if(arg=="--mp2-moments" && response && i+2<argc) {
                // Diagnostic using the two independent project finite-field
                // calculations. Keep all TDHF and rotor data unchanged.
                if(response->co2.momentMethod!=CollisionMomentMethod::RHF)
                    throw std::invalid_argument("Use --mp2-moments with the RHF response directory only.");
                for(auto* p:{&response->co2,&response->n2}) {
                    const double magnitude=number(argv[++i]);
                    if(!magnitude) throw std::invalid_argument("Expected nonzero MP2 quadrupoles.");
                    p->quadrupoleAu*=magnitude/std::abs(p->quadrupoleAu(2,2));
                }
            } else if(arg=="--nitrogen" && !response && !nitrogen && i+4<argc) {
                xN2=number(argv[++i]);
                nitrogen=NitrogenPartner{number(argv[i+1]),number(argv[i+2]),number(argv[i+3])};
                i+=3;
                if(!(xN2>0. && xN2<1. && p.pressureAtm>0. && jWidths))
                    throw std::invalid_argument("Nitrogen needs a fraction in (0,1), positive pressure and --j-widths or --mixing.");
            }
            else if(arg=="--mesh-step" && !p.gridStepCm && i+1<argc) {
                p.gridStepCm=number(argv[++i]);
                if(!p.gridStepCm || !p.columnMolPerCm2 || !p.instrumentFwhmCm)
                    throw std::invalid_argument("--mesh-step requires positive step, column and instrument FWHM.");
            } else if(arg=="--branches" && !branches) {
                if(!p.columnMolPerCm2 || p.instrumentFwhmCm)
                    throw std::invalid_argument("--branches requires a positive column and zero instrument FWHM.");
                branches=true;
            } else if(arg=="--thin" && !thin) {
                if(!p.columnMolPerCm2) throw std::invalid_argument("--thin requires a positive CO2 column.");
                thin=true;
            } else throw std::invalid_argument(usage);
        }
        const auto grid=detectorGrid(gridPath);
        const auto base=archive(argv[2]);
        const auto delta=savedCorrection(base,end>=5 ? argv[4] : nullptr);
        if(response && (!base.spherical() || std::abs(base.radius-response->co2RadiusBohr)>1.e-10))
            throw std::invalid_argument("Use the matching spherical CO2 response and electronic field.");
        simulate(base,delta ? &*delta : nullptr,argv[3],p,grid,thin,nitrogen,xN2,branches,
                 response ? &*response : nullptr,coupling);
    } else throw std::invalid_argument(usage);
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
