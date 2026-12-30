#pragma once
#include "InfraredMeasurement.h"
#include "Vibrations.h"
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <tuple>

namespace HartreeFock::impact {
    struct Component {
        int lower,upper,previous=-1,next=-1;
        std::complex<double> phase{};
        double score=0.,link=0.;
    };

    // Share the sparse same-branch approximation across rotor models.
    // The caller supplies the spin/band key and the signed coherence rate.
    template<class Rates,class Key,class Link>
    std::vector<InfraredLine> chains(const std::vector<RotationalLine>& lines,
            double mass,const Rates& rates,std::vector<Component>& states,
            const std::atomic_bool* cancel,Key key,Link coupling) {
        std::vector<InfraredLine> output;
        output.reserve(lines.size());
        std::vector<int> order(lines.size());
        std::iota(order.begin(),order.end(),0);
        std::sort(order.begin(),order.end(),[&](int i,int j) {
            if(key(i)!=key(j)) return key(i)<key(j);
            return std::tie(states[i].lower,states[i].upper)<std::tie(states[j].lower,states[j].upper);
        });

        // Sparse nearest-resonance approximation to a many-channel relaxation
        // matrix. Only couple optical coherences connected at BOTH ends by a
        // multipole jump, within a single band, branch and spin species.
        // Increase both state indices: a given loss can occur only once per
        // row. The geometric-mean link is bounded by the two half-loss sums.
        std::vector<std::vector<int>> byLower(rates.levels.size());
        for(size_t first=0,last;first<order.size();first=last) {
            last=first;
            while(last<order.size() && key(order[last])==key(order[first])) {
                const int i=order[last++];
                if(states[i].phase!=0. && lines[i].weight) byLower[states[i].lower].push_back(i);
            }
            for(size_t pos=first;pos<last;++pos) {
                if(cancel && *cancel) throw std::runtime_error("Line mixing cancelled.");
                const int i=order[pos];
                auto& a=states[i];
                if(a.phase==0. || !lines[i].weight) continue;
                const auto& line=lines[i];
                int best=-1;
                double priority=0.,link=0.;
                for(const auto& lower:rates.levels[a.lower].jumps) {
                    if(lower.target<=a.lower || lower.target>=int(byLower.size()) ||
                       byLower[lower.target].empty()) continue;
                    for(int j:byLower[lower.target]) {
                        const auto& b=states[j];
                        if(b.upper<=a.upper) continue;
                        const double w=coupling(line,a,b,lower);
                        // Rank by the first-order mixing amplitude per atm.
                        const double delta=std::abs(line.wavenumberCm-lines[j].wavenumberCm);
                        const double score=std::abs(w)/(std::max)(delta,1.e-12);
                        if(score>priority) { priority=score; best=j; link=w; }
                    }
                }
                // Each line proposes its strongest outgoing link. Retain the
                // strongest proposal at each destination. Unused rates still
                // contribute to the linewidth, never to another branch.
                if(best>=0 && priority>states[best].score) {
                    auto& b=states[best];
                    if(b.previous>=0) states[b.previous].next=-1;
                    b.previous=i;
                    b.score=priority;
                    b.link=link;
                    a.next=best;
                }
            }
            for(size_t pos=first;pos<last;++pos) byLower[states[order[pos]].lower].clear();
        }
        for(int root:order) if(states[root].previous<0) {
            for(int i=root;i>=0;i=states[i].next) {
                const auto& t=lines[i];
                const auto& a=states[i];
                output.push_back({t.wavenumberCm,t.weight,mass,rates.width(a.lower,a.upper),a.link});
            }
        }
        if(output.size()!=lines.size()) throw std::logic_error("Molecular relaxation chain lost a line.");
        return output;
    }
}
