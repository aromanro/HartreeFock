#include "CIBenchmark.h"
#include "Basis.h"
#include "CIDetail.h"
#include "RestrictedHartreeFock.h"

#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <thread>
#include <utility>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <psapi.h>
#endif

// Optional release-mode scaling check. Delay the dense allocations until
// after recording all three direct solves' cumulative process high-water marks.
void runCIBenchmark(const Chemistry::Basis& basis, bool fullDenseH8)
{
    using namespace HartreeFock;
    using Clock = std::chrono::steady_clock;
    constexpr double MiB = 1048576.;
    const auto seconds = [](Clock::time_point from, Clock::time_point to) {
        return std::chrono::duration<double>(to-from).count();
    };
    const auto printMemory = [] {
#if defined(_WIN32) && PSAPI_VERSION >= 2
        PROCESS_MEMORY_COUNTERS counters{};
        if (GetProcessMemoryInfo(GetCurrentProcess(), &counters, sizeof(counters))) {
            std::cout << " peak_process_MiB=" << double(counters.PeakWorkingSetSize) / MiB;
            return;
        }
#endif
        std::cout << " peak_process_MiB=unavailable";
    };
    const auto* hydrogen = basis.FindAtomByZ(1);
    if (!hydrogen) throw std::runtime_error("Missing hydrogen basis for the CI benchmark");
    std::cout << std::setprecision(14)
        << "Linear H chains, STO-3G, 1.8 bohr spacing, RHF + direct FCI"
        << " address_bits=" << sizeof(void*) * 8
        << " hardware_threads=" << std::thread::hardware_concurrency()
        << " Eigen_threads=" << Eigen::nbThreads() << '\n';

    // Independent PySCF FCI, balanced alpha and beta populations.
    constexpr double reference[] = {-3.24451733383877, -4.31560208329587, -5.38766317200266};
    std::vector<std::pair<CIIntegrals, CIResult>> small;
    for (int k : {6, 8, 10}) {
        Systems::Molecule chain;
        for (int i = 0; i < k; ++i) {
            chain.atoms.push_back(*hydrogen);
            chain.atoms.back().SetPosition({0.,0.,1.8*i});
        }
        chain.alphaElectrons = chain.betaElectrons = k / 2;
        chain.Init();
        RestrictedHartreeFock hf;
        hf.normalIterAfterDIIS = 0;
        const auto start = Clock::now();
        hf.Init(&chain);
        hf.Calculate();
        const auto scf = Clock::now();
        if (!hf.converged || hf.numberOfOrbitals != k)
            throw std::runtime_error("CI benchmark requires converged STO-3G RHF");
        CIRequest req;
        req.algorithm = CIAlgorithm::Davidson;
        req.stateCount = 1;
        auto result = CalculateFCI(hf,req);
        const auto solved = Clock::now();
        if (result.products == 0 || result.totalHartree.size() != req.stateCount ||
            !(result.residualNorm.maxCoeff() <= req.residualTolerance))
            throw std::runtime_error("CI benchmark did not obtain a converged Davidson root");
        const double error = std::abs(result.totalHartree[0] - reference[k/2-3]);
        std::cout << "H" << k << " M=" << hf.numberOfOrbitals << " K=" << result.space.active.size()
            << " alpha=" << result.space.nAlpha << " beta=" << result.space.nBeta
            << " determinants=" << result.coefficients.rows()
            << " roots=" << result.totalHartree.size() << "/" << req.stateCount
            << " RHF_s=" << seconds(start,scf) << " CalculateFCI_s=" << seconds(scf,solved)
            << " products=" << result.products << " restarts=" << result.restarts
            << " estimate_MiB=" << double(result.workspaceEstimate) / MiB;
        printMemory();
        std::cout << " E_h=" << result.totalHartree[0]
            << " max_residual=" << result.residualNorm.maxCoeff()
            << " PySCF_abs_error=" << error << std::endl;
        if (!(error < 1.e-8)) throw std::runtime_error("CI benchmark differs from PySCF");

        // These are independent verification timings, outside CalculateFCI.
        const auto before = Clock::now();
        auto in = CI::transform(hf,result.orbitalsAO,result.space,CIWorkspaceLimit(req));
        const auto transformed = Clock::now();
        const auto dm = ComputeCIDensity(result,0,0,true);
        const auto computed = Clock::now();
        const double energy = in.core + (in.h.array()*dm.one.array()).sum()
            + .5 * (in.eri.array()*dm.pair.array()).sum();
        std::cout << "  verify_transform_s=" << seconds(before,transformed)
            << " verify_1_2_RDM_s=" << seconds(transformed,computed)
            << " RDM_abs_error=" << std::abs(energy-result.totalHartree[0]) << std::endl;
        if (!(std::abs(energy-result.totalHartree[0]) < 1.e-8))
            throw std::runtime_error("CI benchmark density energy mismatch");
        if (k < 10) small.emplace_back(std::move(in),std::move(result));
    }

    for (const auto& [in, direct] : small) {
        const auto k = direct.space.active.size();
        const auto start = Clock::now();
        if (k == 6 || fullDenseH8) {
            CIRequest req;
            req.space = direct.space;
            req.algorithm = CIAlgorithm::Dense;
            const auto dense = SolveCI(in,req);
            const double error = std::abs(dense.totalHartree[0]-direct.totalHartree[0]);
            std::cout << "H" << k << " dense_solve_s=" << seconds(start,Clock::now())
                << " estimate_MiB=" << double(dense.workspaceEstimate) / MiB
                << " direct_dense_abs_error=" << error;
            printMemory();
            std::cout << std::endl;
            if (!(error < 1.e-8)) throw std::runtime_error("Direct and dense CI benchmark energies disagree");
        } else {
            const auto h = CI::dense(in,CI::Space(direct.space,nullptr));
            const auto x = direct.coefficients.col(0);
            const double residual = (h*x-direct.totalHartree[0]*x).norm();
            std::cout << "H8 dense_build_and_product_s=" << seconds(start,Clock::now())
                << " matrix_MiB=" << double(h.size()) * sizeof(double) / MiB
                << " dense_residual=" << residual;
            printMemory();
            std::cout << std::endl;
            if (!(residual < 1.e-8)) throw std::runtime_error("Direct CI failed the dense H8 residual");
        }
    }
}
