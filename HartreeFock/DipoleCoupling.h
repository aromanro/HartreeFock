#pragma once
#include <cmath>

namespace HartreeFock::detail {
    // <J K, 1 q | J+d K+q> in the Condon-Shortley convention. Summing
    // over space-fixed polarizations and final M gives the squared body
    // amplitude per populated initial M. This counts 2J+1 only once.
    inline double dipoleCoupling(int J, int K, int q, int d)
    {
        if (std::abs(K+q) > J+d || (!J && !d)) return 0.;
        const double j = J, k = K, g = 2.*j+1.;
        if (d == 1) {
            if (!q) return std::sqrt(((j+1.)*(j+1.) - k*k) / ((j+1.)*g));
            return std::sqrt((j+1.+q*k)*(j+2.+q*k)/(2.*(j+1.)*g));
        }
        if (d == -1) {
            if (!q) return -std::sqrt((j*j - k*k) / (j*g));
            return std::sqrt((j-q*k)*(j-1.-q*k)/(2.*j*g));
        }
        if (!q) return k / std::sqrt(j*(j+1.));
        return -q * std::sqrt((j-q*k)*(j+1.+q*k)/(2.*j*(j+1.)));
    }
}
