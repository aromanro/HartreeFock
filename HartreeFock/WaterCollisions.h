#pragma once

#include "InfraredMeasurement.h"
#include "Vibrations.h"

namespace HartreeFock {
    // All collision coefficients are HWHM equivalents in cm^-1/atm of water.
    // State indices are J*J + J + Ka - Kc, equivalently J*J + sublevel.
    struct WaterJump {
        int target;
        double rate, amplitude; // directional rate and signed body amplitude
    };
    struct WaterLevel {
        int J, parity;
        double energyCm, loss;
        std::vector<WaterJump> jumps;
    };
    struct WaterCollisionRates {
        double capture;
        std::vector<WaterLevel> levels;
        std::vector<RotorLevel> transverse; // optical phases for perpendicular bands
        double width(int lower,int upper) const;
        const WaterJump* jump(int from,int to) const;
    };

    void ValidateWaterCollisionTemperature(double temperatureK);
    double WaterCaptureWidth(double temperatureK,double dipoleAu);
    WaterCollisionRates WaterSelfCollisions(double temperatureK,double dipoleAu,
        const Eigen::Vector3d& abc,int exchangeAxis,int maxJ,
        const std::atomic_bool* cancel=nullptr,int order=8,int jobs=0,
        const PropertyProgress& progress={});

    // Input strengths in km/mol. Reorder a private copy into independent
    // relaxation chains. Each mode denotes one VCI lower/upper pair.
    std::vector<InfraredLine> WaterGasLines(const std::vector<RotationalLine>& lines,
        double massU,const WaterCollisionRates& rates,bool mix,
        const std::atomic_bool* cancel=nullptr);
}
