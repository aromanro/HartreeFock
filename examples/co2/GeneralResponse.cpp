// Reuse only the two optimized bond lengths. All permanent moments and
// response data are recomputed by the general molecular collision solver.
#include "GeneralResponse.h"
#include "Vibrations.h"
#include "Basis.h"
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string_view>
#include <utility>

namespace {
using namespace HartreeFock;

struct Partner {
    std::string species;
    double bond, mass, B;
    CollisionParameters response;
};

Partner calculate(const Chemistry::Basis& basis, bool carbon, double bond,
                  const CollisionMomentOptions& options) {
    const std::string name=carbon ? "CO2" : "N2";
    const auto atom=carbon ? "O" : "N";
    const double r=carbon ? bond : .5*bond;
    std::ostringstream xyz;
    xyz<<std::setprecision(17)<<(carbon ? 3 : 2)<<'\n'<<name<<'\n'<<atom<<" 0 0 "<<-r<<'\n';
    if(carbon) xyz<<"C 0 0 0\n";
    xyz<<atom<<" 0 0 "<<r<<'\n';
    std::istringstream input(xyz.str());
    auto m=ReadXYZ(input,basis,GeometryUnit::Bohr);
    m.spherical=true;
    const int d=3*int(m.atoms.size());
    auto rotor=AnalyzeVibrations(m,Eigen::MatrixXd::Zero(d,d));
    if(rotor.rotor!=Rotor::Linear) throw std::runtime_error("Expected a linear rotor.");
    std::cerr<<name<<": "<<m.CountNumberOfContractedGaussians()<<" spherical AOs\n";
    auto p=CalculateCollisionParameters(m,rotor.massesU,nullptr,
        [&](const std::string& stage,std::size_t done,std::size_t total) {
            std::cerr<<name<<"  "<<stage<<"  "<<done<<'/'<<total<<'\n';
        },options);
    if(p.momentMethod!=options.method) throw std::runtime_error("Wrong permanent moment method.");
    if(options.method==CollisionMomentMethod::Composite)
        std::cerr<<name<<"  relaxed MP2 Qzz "<<p.mp2QuadrupoleAu(2,2)<<'\n';
    std::cerr<<name<<"  Qzz "<<p.quadrupoleAu(2,2)<<"  alpha "<<p.alphaAu
             <<"  C6 "<<DispersionC6(p,p)<<'\n';
    return {name,bond,rotor.massesU.sum(),rotor.rotationalCm[1],std::move(p)};
}

void save(const std::filesystem::path& dir,const Partner& carbon,const Partner& nitrogen,
          const std::string& basisName) {
    using namespace co2_response;
    std::filesystem::create_directories(dir);
    const bool corrected=carbon.response.momentMethod==CollisionMomentMethod::Composite;
    std::ofstream out(dir/(corrected ? correctedFile : "parameters.csv")),mp2,lines(dir/"oscillators.csv");
    out.exceptions(std::ios::badbit|std::ios::failbit);
    lines.exceptions(std::ios::badbit|std::ios::failbit);
    out<<std::setprecision(17)<<parametersHeader<<(corrected ? methodHeader : "")<<'\n';
    if(corrected) {
        mp2.open(dir/relaxedFile);
        mp2.exceptions(std::ios::badbit|std::ios::failbit);
        mp2<<std::setprecision(17)<<parametersHeader<<methodHeader<<'\n';
    }
    lines<<std::setprecision(17)<<oscillatorsHeader<<'\n';
    const double cross=DispersionC6(carbon.response,nitrogen.response);
    for(const auto* partner:{&carbon,&nitrogen}) {
        const auto& p=partner->response;
        const double self=DispersionC6(p,p);
        auto record=[&](std::ostream& stream,const Eigen::Vector3d& dipole,const Eigen::Matrix3d& q,
                        const char* method) {
            stream<<partner->species<<','<<partner->bond<<','<<partner->mass<<','<<partner->B;
            for(int i=0;i<3;++i) stream<<','<<dipole[i];
            for(int i=0;i<3;++i) stream<<','<<q(i,i);
            stream<<','<<q(0,1)<<','<<q(0,2)<<','<<q(1,2)<<','<<p.alphaAu<<','<<self
                  <<','<<cross<<','<<p.excitationHartree.size()<<','<<basisName<<','
                  <<(partner==&carbon ? "spherical/optimization.csv.minimum" : "bend-cell/n2.csv")
                  <<method<<'\n';
        };
        record(out,p.dipoleAu,p.quadrupoleAu,corrected ? ",MP2+deltaCCSD(T),aug-cc-pvdz.1.nw" : "");
        if(corrected) record(mp2,p.mp2DipoleAu,p.mp2QuadrupoleAu,",MP2,none");
        for(Eigen::Index i=0;i<p.excitationHartree.size();++i)
            lines<<partner->species<<','<<p.excitationHartree[i]<<','<<p.oscillatorStrength[i]<<'\n';
    }
}
}

int main(int argc,char** argv) try {
    if(argc!=5 && !(argc==8 && std::string_view(argv[5])=="--composite"))
        throw std::invalid_argument("Usage: hartreefock_co2_response aug-cc-pvtz.1.nw "
                                    "optimization.csv.minimum n2.csv output-dir [--composite aug-cc-pvdz.1.nw jobs]");
    std::ifstream minimum(argv[2]),n2(argv[3]);
    std::string tag,name,header;
    double co,nn;
    if(!(minimum>>tag>>std::quoted(name)>>co) || tag!="CO2-minimum-v1" ||
       name!="spherical aug-cc-pvtz.1.nw" || name!="spherical "+std::filesystem::path(argv[1]).filename().string()
       || !(co>0. && std::isfinite(co)))
        throw std::invalid_argument("Expected the spherical MP2/aug-cc-pVTZ CO2 minimum and matching basis.");
    std::string first;
    if(!std::getline(n2,header) || !header.starts_with("N_mass_u,NN_bohr,") ||
       !std::getline(n2,first,',') || !(n2>>nn) || !(nn>0. && std::isfinite(nn)) || n2.peek()!=',')
        throw std::invalid_argument("Expected the N2 minimum from hartreefock_co2_n2.");
    Chemistry::Basis basis,correction;
    basis.Load(argv[1]);
    CollisionMomentOptions options;
    if(argc==8) {
        if(std::filesystem::path(argv[6]).filename()!="aug-cc-pvdz.1.nw")
            throw std::invalid_argument("Expected the spherical aug-cc-pVDZ correction basis.");
        const std::string_view jobs(argv[7]);
        const auto result=std::from_chars(jobs.data(),jobs.data()+jobs.size(),options.jobs);
        if(result.ec!=std::errc{} || result.ptr!=jobs.data()+jobs.size() || options.jobs<0)
            throw std::invalid_argument("Use a nonnegative integer for jobs, or 0 for automatic.");
        correction.Load(argv[6]);
        correction.spherical=true;
        options.method=CollisionMomentMethod::Composite;
        options.correctionBasis=&correction;
    }
    const auto carbon=calculate(basis,true,co,options);
    const auto nitrogen=calculate(basis,false,nn,options);
    save(argv[4],carbon,nitrogen,name);
    if(argc==8) {
        co2_response::load(std::filesystem::path(argv[4])/co2_response::relaxedFile);
        co2_response::load(std::filesystem::path(argv[4])/co2_response::correctedFile);
    } else co2_response::load(argv[4]);
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
