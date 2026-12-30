#pragma once

#include "CO2Field.h"
#include "InfraredMeasurement.h"
#include "IsotopicField.h"
#include "LinearRovibrational.h"
#include <numeric>

namespace co2 {
// Same force fields, isotopes, thermal cutoffs and linear instrument model
// as the spherical NIST comparison. No measured frequencies enter assignments.
inline void bendDecomposition(const std::string& basePath,const std::string& deltaPath,
                              const std::string& outputPrefix) {
    const auto base=loadGrid(basePath,false),delta=loadGrid(deltaPath,true);
    if(base.basis.starts_with("spherical ")!=delta.basis.starts_with("spherical "))
        throw std::invalid_argument("Inconsistent angular basis labels.");
    CO2 model;
    model.radius=base.radius;
    const auto field=model.field(model.combine(base.t,delta.radius,delta.t));
    const auto x=model.position(0,0,0);
    AnharmonicOptions o;
    o.method=AnharmonicMethod::VCI;
    o.basisQuanta=8;
    o.populatedQuanta=3;
    o.maxQuanta=6;
    InfraredMeasurement p;
    p.temperatureK=296.;
    p.instrumentFwhmCm=8.;
    const auto folder=std::filesystem::path(outputPrefix).parent_path();
    if(!folder.empty()) std::filesystem::create_directories(folder);
    auto output=[&](const char* suffix,const char* columns) {
        std::ofstream out(outputPrefix+suffix);
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out.imbue(std::locale::classic());
        out<<std::setprecision(13)<<columns<<'\n';
        return out;
    };
    auto dyad=output("-dyad.csv",
        "isotope,fraction,bend_origin_cm,bend_population,dyad,dyad_origin_cm,hot_origin_cm,"
        "sym_content_pct,bend2_l0_content_pct,ground_to_dyad_km_mol,bend_to_dyad_km_mol");
    // Disjoint components. Split every vibrational transition by delta J.
    enum { fundamental, low, high, l2, hotOther, coldOther, groups };
    const char* names[]={"bend","dyad_lower","dyad_upper","hot_l2","hot_other","cold_other"};
    std::array<std::array<std::vector<InfraredLine>,3>,groups> bins;
    double abundance=0.;
    for(const auto& iso:isotopes) abundance+=iso.fraction;
    for(const auto& iso:isotopes) {
        const Eigen::Vector3d masses(model.m.massesU[0],iso.carbon,iso.oxygen);
        const auto molecule=&iso==isotopes ? IsotopicField{model.m,field} :
            ReweightLinearTriatomic(x,model.m,field,masses);
        const auto warm=AnharmonicInfrared(molecule.field,o,p.temperatureK);
        if(warm.omittedPopulation>.001) throw std::runtime_error("Increase the VCI population cutoff.");
        const auto& c=warm.coefficients;
        const auto row=[&](int a,int b,int s) {
            const Eigen::RowVector4i q(a,b,s,0);
            for(int i=0;i<c.rows();++i) if(warm.basis.row(i)==q) return i;
            throw std::runtime_error("Missing bend basis state.");
        };
        const int bx=row(1,0,0),by=row(0,1,0),xx=row(2,0,0),yy=row(0,2,0),xy=row(1,1,0),sym=row(0,0,1);
        const auto square=[](double t){ return t*t; };
        // The Fermi pair spans the symmetric stretch and the l=0 radial
        // bend overtone. The other two bend overtone states have |l|=2.
        const auto radial=[&](int i){ return .5*square(c(xx,i)+c(yy,i)); };
        const auto stretch=[&](int i){ return square(c(sym,i)); };
        const auto bend=[&](int i){ return square(c(bx,i))+square(c(by,i))>.5; };
        const auto angular=[&](int i){ return square(c(xy,i))+.5*square(c(xx,i)-c(yy,i))>.5; };
        const auto gap=[&](int i){ return warm.levels[i].energyCm-warm.levels[0].energyCm; };
        std::vector<int> pair;
        double bendEnergy=0.,population=0.;
        int components=0;
        for(int i=1;i<c.cols();++i) {
            if(radial(i)+stretch(i)>.5) pair.push_back(i);
            if(bend(i)) {
                bendEnergy+=gap(i);
                population+=warm.levels[i].population;
                ++components;
            }
        }
        if(components!=2 || pair.size()!=2) throw std::runtime_error("Ambiguous CO2 bend assignment.");
        bendEnergy/=components;
        const double fraction=iso.fraction/abundance;
        for(int upper:pair) {
            double ground=0.,hot=0.;
            for(const auto& l:warm.lines) if(l.upper==upper) {
                if(!l.lower) ground+=l.weight;
                if(bend(l.lower)) hot+=l.weight;
            }
            dyad<<iso.name<<','<<fraction<<','<<bendEnergy<<','<<population<<','
                <<(upper==pair.front()?"lower":"upper")<<','<<gap(upper)<<','<<gap(upper)-bendEnergy
                <<','<<100.*stretch(upper)<<','<<100.*radial(upper)<<','
                <<ground*IRKmPerMolFactor<<','<<hot*IRKmPerMolFactor<<'\n';
        }
        const auto lines=LinearRovibrationalBands(molecule.modes,molecule.field,warm,p.temperatureK,masses[0]==masses[2]);
        for(const auto& l:lines) {
            const double area=l.weight*IRKmPerMolFactor;
            if(area<1.e-10) continue;
            int group=!l.lower ? (bend(l.upper)?fundamental:coldOther) : hotOther;
            if(bend(l.lower)) {
                if(l.upper==pair[0]) group=low;
                else if(l.upper==pair[1]) group=high;
                else if(l.upperL==2 && angular(l.upper)) group=l2;
            }
            bins[group][1+l.upperJ-l.lowerJ].push_back({l.wavenumberCm,area*fraction,masses.sum()});
        }
    }

    // Simpson integration on a finer grid includes the instrument tails at
    // the edges of the specified window. The displayed peak is sampled on
    // the 4 cm^-1 NIST grid, with one common normalization for all components.
    constexpr int n=1800;
    std::vector<double> grid(n+1);
    for(int i=0;i<=n;++i) grid[i]=560.+i*.1;
    using Branches=std::array<double,3>;
    std::array<Branches,groups> areas{};
    std::vector<std::array<Branches,groups>> y(n+1);
    std::vector<double> total(n+1);
    for(int g=0;g<groups;++g) for(int b=0;b<3;++b) {
        const auto density=SampleInfrared(bins[g][b],grid,p);
        for(int i=0;i<=n;++i) {
            y[i][g][b]=density[i];
            total[i]+=density[i];
            areas[g][b]+=density[i]*(.1/3.)*((!i || i==n)?1:(i%2?4:2));
        }
    }
    double scale=0.;
    for(int i=20;i<n;i+=40) scale=(std::max)(scale,total[i]);
    if(!(scale>0.)) throw std::runtime_error("No calculated bend band.");
    auto components=output("-components.csv",
        "cm_inv,km_mol_per_cm_inv,total,P,Q,R,bend_P,bend_Q,bend_R,hot,dyad_lower,dyad_upper,hot_l2,hot_other,cold_other");
    const auto sum=[](const Branches& b){ return b[0]+b[1]+b[2]; };
    const auto combine=[](const std::array<Branches,groups>& a) {
        Branches result{};
        for(const auto& group:a) for(int j=0;j<3;++j) result[j]+=group[j];
        return result;
    };
    for(int i=20;i<n;i+=40) {
        const auto& a=y[i];
        components<<grid[i]<<','<<total[i]<<','<<total[i]/scale;
        for(double value:combine(a)) components<<','<<value/scale;
        for(double value:a[fundamental]) components<<','<<value/scale;
        components<<','<<(sum(a[low])+sum(a[high])+sum(a[l2])+sum(a[hotOther]))/scale;
        for(int g=low;g<groups;++g) components<<','<<sum(a[g])/scale;
        components<<'\n';
    }
    auto stats=output("-areas.csv","component,P_km_mol,Q_km_mol,R_km_mol,total_km_mol,share_pct");
    const auto integrated=combine(areas);
    const auto report=[&](const char* label,const Branches& a) {
        stats<<label<<','<<a[0]<<','<<a[1]<<','<<a[2]<<','<<sum(a)<<','<<100.*sum(a)/sum(integrated)<<'\n';
    };
    for(int g=0;g<groups;++g) report(names[g],areas[g]);
    report("all",integrated);
}
}
