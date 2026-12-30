#pragma once

#include <cmath>
#include <stdexcept>

namespace HartreeFock::EOM {
    // Both counts include spin. Use the same estimate before a costly
    // sequence of grid calculations and at the actual CC solve.
    inline double WorkspaceBytes(int o,int v) {
        if(o<0 || v<0) throw std::invalid_argument("Invalid CCSD spin orbital counts.");
        if(!o || !v) return 0.;
        // Budget the pair cache and transformation, ordered intermediates,
        // tangent buffers, DIIS history and contraction workspaces.
        const double ov=double(o)*v;
        return std::pow(double(o)+v,4)+8.*(60*ov*ov+
            5*ov*(double(o)*o+double(v)*v)+6*std::pow(double(o),4));
    }

    inline void CheckWorkspace(int o,int v,unsigned workspaceMiB) {
        const double limitMiB=sizeof(void*)==8 || workspaceMiB<409.6 ? workspaceMiB : 409.6;
        if(WorkspaceBytes(o,v)>limitMiB*1024*1024)
            throw std::length_error("CCSD workspace too large. Choose a smaller basis set.");
    }
}
