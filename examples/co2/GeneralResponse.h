#pragma once
#include "CollisionParameters.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>

namespace co2_response {
struct Data {
    HartreeFock::CollisionParameters co2,n2;
    double co2RadiusBohr, nitrogenBcm, nitrogenMassU;
};

inline constexpr char parametersHeader[] =
    "species,bond_bohr,mass_u,B_cm_inv,mu_x_au,mu_y_au,mu_z_au,Q_xx_au,Q_yy_au,Q_zz_au,"
    "Q_xy_au,Q_xz_au,Q_yz_au,alpha_au,C6_self_au,C6_cross_au,states,basis,geometry_source";
inline constexpr char oscillatorsHeader[] = "species,energy_hartree,oscillator_strength";
inline constexpr char methodHeader[] = ",moment_method,correction_basis";
inline constexpr char relaxedFile[] = "parameters-mp2.csv";
inline constexpr char correctedFile[] = "parameters-composite.csv";

// This cache is specific to the two spherical aug-cc-pVTZ molecules, both
// aligned on laboratory z. Restore all singlet states, including dark ones.
inline Data load(const std::filesystem::path& sourcePath) {
    using Method=HartreeFock::CollisionMomentMethod;
    // Keep the original RHF directory interface. The two correlated tables
    // are selected explicitly and share a single TDHF oscillator list.
    const bool corrected=sourcePath.filename()==correctedFile;
    const bool correlated=corrected || sourcePath.filename()==relaxedFile;
    const auto dir=correlated ? sourcePath.parent_path() : sourcePath;
    std::ifstream params(correlated ? sourcePath : dir/"parameters.csv"),osc(dir/"oscillators.csv");
    auto line=[](std::istream& source) {
        std::string s;
        if(!std::getline(source,s)) throw std::runtime_error("Missing or incomplete CO2 response cache.");
        if(!s.empty() && s.back()=='\r') s.pop_back();
        return s;
    };
    auto row=[&](std::istream& source) {
        auto s=line(source);
        std::replace(s.begin(),s.end(),',',' ');
        return std::istringstream(s);
    };
    if(line(params)!=std::string(parametersHeader)+(correlated ? methodHeader : "") ||
       line(osc)!=oscillatorsHeader)
        throw std::runtime_error("Expected matching response tables from hartreefock_co2_response.");
    Data data{};
    double cross[2];
    auto close=[](double a,double b) { return b>0. && std::abs(a-b)<1.e-10*b; };
    for(int k=0;k<2;++k) {
        auto& p=k ? data.n2 : data.co2;
        auto& q=p.quadrupoleAu;
        auto& mu=p.dipoleAu;
        auto in=row(params);
        std::string species,basis,file,geometry,extra;
        double r,mass,B,self;
        int states;
        if(!(in>>species>>r>>mass>>B>>mu[0]>>mu[1]>>mu[2]>>q(0,0)>>q(1,1)>>q(2,2)
               >>q(0,1)>>q(0,2)>>q(1,2)>>p.alphaAu>>self>>cross[k]>>states>>basis>>file>>geometry) ||
           species!=(k ? "N2" : "CO2") || states!=(k ? 595 : 1397) ||
           !(r>0. && mass>0. && B>0. && std::isfinite(r+mass+B)) ||
           basis!="spherical" || file!="aug-cc-pvtz.1.nw" ||
           geometry!=(k ? "bend-cell/n2.csv" : "spherical/optimization.csv.minimum"))
            throw std::runtime_error("Invalid parameters for the spherical CO2/N2 collision example.");
        if(correlated) {
            std::string method,correction;
            if(!(in>>method>>correction) || method!=(corrected ? "MP2+deltaCCSD(T)" : "MP2") ||
               correction!=(corrected ? "aug-cc-pvdz.1.nw" : "none"))
                throw std::runtime_error("Expected the selected correlated moments with a matching basis.");
            p.momentMethod=corrected ? Method::Composite : Method::MP2;
        }
        if(in>>extra) throw std::runtime_error("Unexpected parameter column.");
        if(k) { data.nitrogenMassU=mass; data.nitrogenBcm=B; }
        else data.co2RadiusBohr=r;
        q(1,0)=q(0,1); q(2,0)=q(0,2); q(2,1)=q(1,2);
        const Eigen::Vector3d axial(-.5*q(2,2),-.5*q(2,2),q(2,2));
        if(!(mu.norm()<1.e-7 && (q-axial.asDiagonal().toDenseMatrix()).norm()<1.e-7))
            throw std::runtime_error("Expected centrosymmetric linear partners along z.");
        p.excitationHartree.resize(states);
        p.oscillatorStrength.resize(states);
        for(int i=0;i<states;++i) {
            std::string label;
            auto state=row(osc);
            if(!(state>>label>>p.excitationHartree[i]>>p.oscillatorStrength[i]) ||
               state>>extra || label!=species) throw std::runtime_error("Invalid TDHF oscillator record.");
        }
        if(!close(p.alphaImaginaryAu(0.),p.alphaAu) || !close(DispersionC6(p,p),self))
            throw std::runtime_error("TDHF oscillator sums disagree with the saved polarizability or C6.");
    }
    if(params>>std::ws && params.peek()!=EOF) throw std::runtime_error("Extra parameters.");
    if(osc>>std::ws && osc.peek()!=EOF) throw std::runtime_error("Extra oscillator strengths.");
    if(!close(DispersionC6(data.co2,data.n2),cross[0]) || !close(cross[0],cross[1]))
        throw std::runtime_error("TDHF oscillator sums disagree with the saved cross dispersion.");
    return data;
}
}
