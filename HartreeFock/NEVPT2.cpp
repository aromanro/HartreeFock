#include "MRPT2Space.h"
#include <algorithm>
#include <cmath>

namespace HartreeFock::PT {
    static void nearest(std::optional<double>& x,double d)
    {
        if (!x || std::abs(d)<std::abs(*x)) x=d;
    }

    void stronglyContracted(const Problem& job)
    {
        auto& out=job.out;
        patterns(job.a,[&](const Pattern& key) {
            CI::check(job.parent.stop);
            auto& cls=out.classes[key.type()];
            ++cls.patterns;
            const double shift=key.offset(job.a)-out.parentHartree;
            double n=0.,w=0.;
            for (const Sector& spin : sectors(key,job.a,job.s)) {
                const auto t=Clock::now();
                const CI::Space space(CI::allActive(job.a.k,spin.na,spin.nb),job.parent.stop);
                const auto x=job.source(spin,space);
                out.candidateRows+=space.dim;
                out.sourceSeconds+=seconds(t);
                const double weight=x.squaredNorm();
                if (weight==0.) continue;
                // With contiguous spectator blocks the embedding phase is
                // constant within a spin sector. Direct already includes core.
                const auto start=Clock::now();
                const auto y=CI::Direct(job.a.active,space).apply(x);
                w+=x.dot(y)+shift*weight;
                n+=weight;
                out.solveSeconds+=seconds(start);
            }
            // One denominator per spatial pattern, including all spin assignments.
            cls.sourceNormSquared+=n;
            out.sourceNormSquared+=n;
            if (n<=job.options.sourceThreshold) {
                cls.discardedNormSquared+=n;
                return;
            }
            const double gap=w/n;
            if (!std::isfinite(gap) || std::abs(gap)<1.e-10 || (gap<0. && out.sectorRoot==0))
                throw std::runtime_error("Invalid Dyall denominator. Check the CAS and parent root.");
            if (gap<1.e-4) out.intruder=true;
            nearest(cls.closestDenominator,gap);
            if (!out.closestDenominator || std::abs(gap)<std::abs(*out.closestDenominator))
                out.closestCoupling=std::sqrt(n);
            nearest(out.closestDenominator,gap);
            out.largestAmplitude=(std::max)(out.largestAmplitude,std::sqrt(n)/std::abs(gap));
            ++cls.retainedPatterns;
            cls.correctionHartree-=n/gap;
            out.correctionHartree-=n/gap;
            out.firstOrderNormSquared+=n/(gap*gap);
        });
        if (out.firstOrderNormSquared>1./9.) out.intruder=true;
    }
}
