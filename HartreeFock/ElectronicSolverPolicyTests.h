#pragma once

#include "CISRoots.h"
#include "TDHFDavidson.h"
#include <stdexcept>

inline void checkElectronicSolverPolicy()
{
    using namespace HartreeFock;
    using Block = ElectronicBlock;
    using Channel = CISRoots::Channel;
    using Algorithm = Spectral::CISAlgorithm;
    using Eigen::VectorXd;
    using Eigen::MatrixXd;
    constexpr int largest = (std::numeric_limits<int>::max)();
    static_assert(cisGuessWindow(1,false)==2 && cisGuessWindow(1,true)==4);
    static_assert(cisGuessWindow(4,false)==5 && cisGuessWindow(4,true)==7);
    static_assert(cisGuessWindow(largest,false)==largest && cisGuessWindow(largest,true)==largest);
    static_assert(cisGuessWindow(0,false)==0 && cisGuessWindow(-1,true)==0);
    auto boundary = [](Block b, int roots, int n) {
        if (automaticDavidson(b,n-1,roots) || !automaticDavidson(b,n,roots))
            throw std::runtime_error("Wrong electronic solver crossover");
    };
    boundary(Block::Singlet,1,1024);
    boundary(Block::Triplet,1,576);
    boundary(Block::UCIS,1,1152);
    boundary(Block::TDHF,1,(std::min)(2048,denseResponseLimit));
    boundary(Block::UTDHF,1,1728);
    boundary(Block::Singlet,2,1984);
    boundary(Block::Singlet,3,2688);
    boundary(Block::Singlet,4,3456);
    boundary(Block::Triplet,3,960);
    boundary(Block::UCIS,4,1728);
    boundary(Block::TDHF,3,(std::min)(2304,denseResponseLimit));
    boundary(Block::TDHF,4,(std::min)(2688,denseResponseLimit));
    boundary(Block::UTDHF,4,1728);
    boundary(Block::UCIS,6,2432);
    boundary(Block::UTDHF,6,(std::min)(2592,denseResponseLimit));
    boundary(Block::UnrestrictedSeed,1,112);
    boundary(Block::UnrestrictedSeed,2,224);
    boundary(Block::UnrestrictedSeed,3,432);
    boundary(Block::UnrestrictedSeed,5,720);
    if (automaticDavidson(Block::UnrestrictedSeed,927,6) ||
        automaticDavidson(Block::RestrictedSeed,468,1))
        throw std::runtime_error("Unexpected automatic iterative EOM seeds");
    if constexpr (sizeof(void*) == 8) {
        boundary(Block::Singlet,5,5120);
        boundary(Block::Triplet,5,1344);
        boundary(Block::UCIS,5,2176);
        boundary(Block::TDHF,5,4480);
        boundary(Block::UTDHF,5,2432);
        boundary(Block::Singlet,64,8192);
        boundary(Block::TDHF,64,4480);
    }
    for (auto block : {Block::Singlet,Block::Triplet,Block::UCIS,Block::TDHF,Block::UTDHF}) {
        if (automaticDavidson(block,8192,0) || automaticDavidson(block,8192,1025) ||
            automaticDavidson(block,8192,8192) || !automaticDavidson(block,8192,1024))
            throw std::runtime_error("Automatic did not respect partial and complete windows");
    }
    // The projected cost is shared with SOC preflight. A guard root or a
    // different spin can move the same dimension to the other solver.
    if (CISRoots::useDense(1024,2,Algorithm::Automatic,false,Channel::Triplet) ||
        !CISRoots::useDense(1024,2,Algorithm::Automatic,false,Channel::Singlet) ||
        CISRoots::useDense(1024,1,Algorithm::Automatic,false,Channel::Singlet) ||
        !CISRoots::useDense(1024,1,Algorithm::Automatic,false,Channel::Unrestricted) ||
        CISRoots::useDense(130,5,Algorithm::Davidson) ||
        !CISRoots::useDense(1024,1,Algorithm::Dense) ||
        !CISRoots::useDense(1024,1024,Algorithm::Davidson))
        throw std::runtime_error("Electronic solver selection lost spin, guard or manual choice");

    // With one UCIS zero mode, a one-state request needs a second root.
    // Verify that the widened search actually switches from iterative to dense.
    VectorXd diag = VectorXd::LinSpaced(1152,0.,1.);
    bool applied=false, dense=false;
    const CISRoots expanded(Channel::Unrestricted,{1,0.},diag.size(),
        [&]() -> MatrixXd { dense=true; return diag.asDiagonal(); },
        [&] { return diag; },
        [&](const VectorXd& x) -> VectorXd { applied=true; return diag.cwiseProduct(x); });
    if (!applied || !dense || expanded.algorithm!=Algorithm::Dense ||
        expanded.first!=1 || std::abs(expanded.eigenvalues()[1]-diag[1])>1.e-12)
        throw std::runtime_error("Automatic UCIS did not reconsider a widened zero-mode window");

    // Eight triplet roots fit the iterative policy at this dimension.
    // A broad energy cutoff then expands the window to sixteen.
    struct DenseRequested {};
    VectorXd cut = VectorXd::LinSpaced(2048,1.,2.);
    applied=false;
    try {
        CISRoots(Channel::Triplet,{0,3.*Hartree},cut.size(),
            []()->MatrixXd { throw DenseRequested{}; },[&]{ return cut; },
            [&](const VectorXd& x)->VectorXd { applied=true; return cut.cwiseProduct(x); });
        throw std::runtime_error("CIS cutoff expansion never switched to dense");
    } catch (const DenseRequested&) {
        if (!applied) throw std::runtime_error("Automatic CIS cutoff skipped the iterative window");
    }

    // At the response memory threshold, the default search space for a
    // one-eighth request is too large. A compact restart still fits.
    constexpr int partial = denseResponseLimit / 8;
    if (TDHF::subspaceCapacity(100,0,1)!=48 || TDHF::subspaceCapacity(20,2,5)!=18 ||
        TDHF::subspaceCapacity(denseResponseLimit,0,partial)!=4*partial+4)
        throw std::runtime_error("Incorrect TDHF workspace selection");
    try {
        TDHF::subspaceCapacity(2*denseResponseLimit,0,2*partial);
        throw std::runtime_error("Oversized TDHF search exceeded its budget");
    } catch (const std::length_error&) {}

    // Test the TDHF dispatcher without constructing a large response matrix.
    // Touching the diagonal means it actually entered the iterative branch.
    struct Iterative {};
    const std::atomic_bool stop{false};
    auto element=[](Eigen::Index,Eigen::Index)->double { throw Iterative{}; };
    const TDHF::Operator op{1728,stop,element,element};
    MatrixXd positions=MatrixXd::Zero(op.size,3);
    auto enters=[&](Spectral::ExcitationLimits limits, bool unrestricted) {
        try {
            TDHF::selected(op,limits,unrestricted ? &positions : nullptr);
            return false;
        } catch (const Iterative&) { return true; }
    };
    if (!enters({1},true) || enters({0},false) ||
        (sizeof(void*)==8 && (enters({1},false) || enters({5},true) || enters({0,1.},true))) ||
        !enters({5,0.,Algorithm::Davidson},true) || enters({1,0.,Algorithm::Dense},false))
        throw std::runtime_error("TDHF or UTDHF dispatcher ignored method, limits or override");

    // Nonconvergence is recoverable only for Automatic and modest dense storage.
    auto fail=[](const VectorXd&)->VectorXd { throw CI::DavidsonConvergenceError("iteration limit"); };
    const CISRoots retried(Channel::Unrestricted,{1},diag.size(),
        [&]()->MatrixXd { return diag.asDiagonal(); },[&]{return diag;},fail);
    if (retried.algorithm!=Algorithm::Dense || retried.first!=1)
        throw std::runtime_error("Expected bounded UCIS dense retry");
    // The high-energy scale probe for a zero mode is part of the same
    // iterative attempt. Trigger stagnation on its highest diagonal seed.
    bool probed=false;
    try {
        CISRoots(Channel::Unrestricted,{1},diag.size(),
            []()->MatrixXd { throw DenseRequested{}; },[&]{ return diag; },
            [&](const VectorXd& x)->VectorXd {
                if (std::abs(x[x.size()-1])>.99) {
                    probed=true;
                    return fail(x);
                }
                return diag.cwiseProduct(x);
            });
        throw std::runtime_error("UCIS upper root did not request a dense retry");
    } catch (const DenseRequested&) {
        if (!probed) throw std::runtime_error("UCIS zero mode skipped the upper root");
    }
    const auto forbidden=[]()->MatrixXd { throw std::runtime_error("Unexpected dense fallback"); };
    try {
        CISRoots(Channel::Singlet,{1},largest,forbidden,
            []()->VectorXd { throw std::runtime_error("Oversized CIS search requested the diagonal"); },fail);
        throw std::runtime_error("Oversized CIS search exceeded its budget");
    } catch (const std::length_error&) {}
    for (int n : {1152,denseCISLimit}) {
        const auto method = n==1152 ? Algorithm::Davidson : Algorithm::Automatic;
        try {
            CISRoots(Channel::Unrestricted,{1,0.,method},n,forbidden,
                [n] {return VectorXd::Ones(n);},fail);
            throw std::runtime_error("Unexpected UCIS recovery");
        } catch (const CI::DavidsonConvergenceError&) {}
    }
    auto stagnate=[](Eigen::Index,Eigen::Index)->double {
        throw CI::DavidsonConvergenceError("stagnated");
    };
    if constexpr (sizeof(void*)==8) {
        const TDHF::Operator restricted{2048,stop,stagnate,stagnate};
        if (TDHF::selected(restricted,{1})) throw std::runtime_error("TDHF dense retry not requested");
    }
    const TDHF::Operator slow{1728,stop,stagnate,stagnate};
    if (TDHF::selected(slow,{1},&positions)) throw std::runtime_error("UTDHF dense retry not requested");
    try {
        TDHF::selected(slow,{1,0.,Algorithm::Davidson},&positions);
        throw std::runtime_error("Forced UTDHF Davidson unexpectedly retried");
    } catch (const CI::DavidsonConvergenceError&) {}
    const TDHF::Operator large{denseResponseLimit,stop,stagnate,stagnate};
    try {
        TDHF::selected(large,{1});
        throw std::runtime_error("TDHF retried at the dense memory cap");
    } catch (const CI::DavidsonConvergenceError&) {}
}
