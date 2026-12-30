#pragma once
#include "GeneralResponse.h"
#include "LinearRovibrational.h"
#include "MolecularCollisions.h"
#include <algorithm>
#include <cmath>
#include <iostream>

namespace co2_response {
    // The full four-mode spectrum already contains thermal and isotope
    // populations. Change only the collision matrix on these components.
    inline HartreeFock::MolecularCollisionRates rates(const Data& response,
            const HartreeFock::NormalModes& m, double temperature, double n2Fraction,
            int j, int l, int order=8) {
        using namespace HartreeFock;
        NormalModes n;
        n.rotor=Rotor::Linear;
        n.axes=m.axes; // both geometries along z
        n.massesU=Eigen::Vector2d::Constant(.5*response.nitrogenMassU);
        n.rotationalCm={0.,response.nitrogenBcm,response.nitrogenBcm};
        // Self bath of the current isotopologue. Identical 16O ends have
        // only even J in the ground vibrational state. 14N2 has weights 6:3.
        const bool same=m.massesU[0]==m.massesU[2];
        const CollisionSpecies self{m,response.co2,1.,same ? 0. : 1.}, foreign{n,response.n2,2.,1.};
        return MolecularCollisions(self,n2Fraction ? &foreign : nullptr,1.-n2Fraction,temperature,
                                   j,l,nullptr,0,{},order);
    }

    inline void append(std::vector<HartreeFock::InfraredLine>& output,
            const std::vector<HartreeFock::LinearRovibrationalLine>& input,
            double mass,double fraction,double cutoff,const HartreeFock::MolecularCollisionRates& model,
            bool mixing) {
        using namespace HartreeFock;
        const auto start=output.size();
        AppendLinearMolecularGasLines(output,input,mass,fraction,cutoff,model,mixing);
        size_t selected=0;
        double expected=0.;
        for(const auto& t:input) {
            const double area=t.weight*IRKmPerMolFactor;
            if(area<cutoff || !(area>0.)) continue;
            ++selected;
            expected+=area*fraction;
        }
        double total=0.;
        size_t links=0;
        for(size_t i=start;i<output.size();++i) {
            const auto& t=output[i];
            total+=t.strengthKmPerMol;
            if(t.transferFromPrevious) ++links;
        }
        if(output.size()-start!=selected || std::abs(total-expected)>1.e-10*expected || (mixing && !links))
            throw std::runtime_error("Molecular CO2 line count, strength or mixing check failed.");
        std::cerr<<"Molecular collisions  "<<selected<<" retained  "<<links<<" links  "
                 <<total<<" km/mol  capture "<<model.capture<<" cm^-1/atm\n";
    }
}
