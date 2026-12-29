#include "RelativityDetail.h"
#include "CASSCF.h"
#include "CISRoots.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "SpinProjectedTransitionTests.h"
#include "UnrestrictedHartreeFock.h"
#include <Eigen/Eigenvalues>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace {
    using namespace HartreeFock;
    using Eigen::MatrixXd;
    using Eigen::MatrixXcd;
    using Eigen::VectorXd;

    void require(bool condition, const char* message)
    {
        if (!condition) throw std::runtime_error(message);
    }

    template<class Error, class F> void reject(const char* label, F attempt)
    {
        try { attempt(); }
        catch (const Error&) { return; }
        catch (const std::exception& e) {
            throw std::runtime_error(std::string("Unexpected exception for ")+label+": "+e.what());
        }
        throw std::runtime_error(std::string("Relativistic calculation accepted ")+label);
    }

    Systems::Molecule primitive(const char* type, double exponent)
    {
        Systems::Molecule m;
        m.atoms.emplace_back(1);
        m.atoms.front().AddShell(type);
        m.atoms.front().shells.front().AddGaussians(exponent);
        m.Normalize();
        m.alphaElectrons = 1;
        m.Init();
        return m;
    }

    void integralTests()
    {
        auto m = primitive("P",1.);
        const auto ao = CalculateSpinOrbitIntegrals(m);
        require(ao.skewResidual < 1.e-11, "SOC raw skew residual");
        const double pi = std::acos(-1.);
        const double radial = 4.*pi/3.*std::pow(2./pi,1.5);
        for (int b = 0; b < 3; ++b) {
            MatrixXd expected = MatrixXd::Zero(3,3);
            expected((b+1)%3,(b+2)%3) = radial;
            expected((b+2)%3,(b+1)%3) = -radial;
            require((ao.K[b]-expected).norm() < 1.e-11, "Signed normalized p-shell SOC");
        }
        SpinOrbitOptions screened;
        screened.charge = SpinOrbitCharge::Effective;
        screened.source = "Synthetic charge scaling";
        reject<std::invalid_argument>("missing effective charges",[&]{ CalculateSpinOrbitIntegrals(m,screened); });
        screened.effectiveZ[1] = .25;
        const auto small = CalculateSpinOrbitIntegrals(m,screened);
        require(small.charges[0] == .25 && m.atoms[0].Z == 1 && small.source == screened.source &&
            (small.K[2]-.25*ao.K[2]).norm() < 1.e-13, "SOC screening changed nuclear charges");
        screened.source.clear();
        reject<std::invalid_argument>("unsourced effective charges",[&]{ CalculateSpinOrbitIntegrals(m,screened); });
        std::atomic_bool stop{true};
        reject<std::runtime_error>("cancelled SOC integrals",[&]{ CalculateSpinOrbitIntegrals(m,{},&stop); });

        m.atoms.push_back(primitive("S",.8).atoms.front());
        m.atoms.back().SetPosition({.37,-.29,1.14});
        m.Init();
        const auto original = CalculateSpinOrbitIntegrals(m);
        // PySCF 2.15.1 int1e_prinvxp, tests/relativity_reference.py.
        // Change just the element tag to select individual unit potentials.
        auto centers = m;
        centers.atoms.back().Z = 2;
        screened.source = "Separate unit potentials";
        screened.effectiveZ = {{1,1.},{2,0.}};
        const auto first = CalculateSpinOrbitIntegrals(centers,screened);
        screened.effectiveZ = {{1,0.},{2,1.}};
        const auto second = CalculateSpinOrbitIntegrals(centers,screened);
        require(std::abs(first.K[1](0,3)+.6776492566238) < 1.e-11 &&
            std::abs(first.K[2](0,3)+.1723844600183) < 1.e-11 &&
            std::abs(second.K[2](0,1)-.394301895092346) < 1.e-11 &&
            std::abs(second.K[1](0,3)) < 1.e-11 &&
            (original.K[2]-first.K[2]-second.K[2]).norm() < 1.e-11,
            "Individual spin-orbit centers vs PySCF");
        for (auto& atom : m.atoms) {
            const auto r = atom.position;
            atom.SetPosition({r.Z+.4,r.X+.2,r.Y-.3}); // cyclic rotation and translation
        }
        const auto moved = CalculateSpinOrbitIntegrals(m);
        const int to[] = {1,2,0,3};
        for (int b = 0; b < 3; ++b)
            for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j)
                require(std::abs(moved.K[to[b]](to[i],to[j])-original.K[b](i,j)) < 1.e-11,
                    "SOC rotation or translation covariance");
    }

    SpinFreeManifold emptyStates(std::vector<SpinComponent> components)
    {
        SpinFreeManifold states;
        const auto n = components.size();
        states.components = std::move(components);
        states.spinOrbit = MatrixXcd::Zero(n,n);
        for (auto& axis : states.dipoles) axis = MatrixXcd::Zero(n,n);
        return states;
    }

    void interactionTests()
    {
        constexpr SpinOrbital alpha{Spin::Alpha,2}, beta{Spin::Beta,2};
        static_assert(alpha.interleavedIndex() == 5 && RelativityDetail::spinSlot(alpha,4) == 2);
        static_assert(beta.interleavedIndex() == 4 && RelativityDetail::spinSlot(beta,4) == 6);
        // Spherical p orbitals in m_l = -1,0,+1 order. This oracle uses
        // angular momentum ladders independently of the Cartesian AO code.
        std::vector<SpinComponent> labels;
        for (int p = 0; p < 4; ++p) for (int m : {-1,1})
            labels.push_back({p,1,m,p ? -.2 : -.5});
        auto p = emptyStates(labels);
        constexpr double zeta = .002;
        for (int orbital = 1; orbital < 4; ++orbital) {
            const int i = orbital*2;
            p.spinOrbit(i,i) = -.5*zeta*(orbital-2);
            p.spinOrbit(i+1,i+1) = .5*zeta*(orbital-2);
            if (orbital < 3)
                p.spinOrbit(i+1,i+2) = p.spinOrbit(i+2,i+1) = zeta/std::sqrt(2.);
            auto& dipole = p.dipoles[orbital-1];
            for (int spin : {0,1}) dipole(spin,i+spin) = dipole(i+spin,spin) = 1.;
        }
        auto result = InteractSpinStates(p);
        require((result.totalHartree.segment(2,2).array()+.2+zeta).abs().maxCoeff() < 1.e-13 &&
            (result.totalHartree.tail(4).array()+.2-.5*zeta).abs().maxCoeff() < 1.e-13 &&
            result.hermiticityResidual < 1.e-13 && result.eigenpairResidual < 1.e-13,
            "Synthetic p1 L.S eigenvalues");
        double weak = 0., strong = 0.;
        for (const auto& line : result.lines)
            (line.upperState < 4 ? weak : strong) += result.populations.at(line.lowerState)*line.getDipoleStrength();
        require(std::abs(weak-1.) < 1.e-12 && std::abs(strong-2.) < 1.e-12 &&
            result.lines.size() == 20, "Unpolarized 1:2 strengths and forbidden lines");
        result.setBoltzmannPopulations(10000.);
        const auto& line = result.lines.back();
        require(std::abs(std::accumulate(result.populations.begin(),result.populations.end(),0.)-1.) < 1.e-12 &&
            result.getPhotonRate(line) == result.populations[line.upperState]*line.getEinsteinA() &&
            result.getEmittedPowerHartreePerSecond(line) == line.energy*result.getPhotonRate(line),
            "Resolved SOC thermal populations or rates");
        p.spinOrbit(2,3) = 1.;
        reject<std::invalid_argument>("non-Hermitian SOC matrix",[&]{ InteractSpinStates(p); });
        p.spinOrbit(2,3) = 0.;
        p.components.pop_back();
        reject<std::invalid_argument>("incomplete spin multiplet",[&]{ InteractSpinStates(p); });

        auto mixed = emptyStates({{0,0,0,-1.},{1,0,0,-.7},{2,2,0,-.8},{2,2,2,-.8},{2,2,-2,-.8}});
        mixed.dipoles[0](0,1) = mixed.dipoles[0](1,0) = 1.;
        mixed.spinOrbit(1,2) = std::complex<double>(0.,.01);
        mixed.spinOrbit(2,1) = std::conj(mixed.spinOrbit(1,2));
        const auto dark = InteractSpinStates(mixed);
        const double angle = .5*std::atan2(.02,.1);
        require(std::abs(std::norm(dark.dipoles[0](0,1))-std::pow(std::sin(angle),2)) < 1.e-12 &&
            std::abs(dark.dipoles[0](0,2)) < 1.e-13 && std::abs(dark.dipoles[0](0,3)) < 1.e-13,
            "Intensity borrowing and uncoupled triplet projections");
        mixed.spinOrbit *= 1.e-6;
        const auto tiny = InteractSpinStates(mixed);
        const double borrowed = std::norm(tiny.dipoles[0](0,1));
        require(borrowed > 0. && borrowed < 1.e-12, "Weak complex dipole discarded");

        mixed.dipoles[0](0,2) = mixed.dipoles[0](2,0) = .1;
        reject<std::invalid_argument>("spin-changing electric dipole",[&]{ InteractSpinStates(mixed); });
        const auto parity = emptyStates({{0,0,0,-1.},{1,1,-1,-.5},{1,1,1,-.5}});
        reject<std::invalid_argument>("mixed integer and half-integer spins",[&]{ InteractSpinStates(parity); });

        // A chain of unresolved adjacent gaps must have one consistent
        // population even below the energy scale of the splittings.
        auto chain = emptyStates({{0,0,0,0.},{1,0,0,7.e-12},{2,0,0,14.e-12},{3,0,0,.2}});
        auto unresolved = InteractSpinStates(chain);
        const std::vector<double> equal {1./3.,1./3.,1./3.,0.};
        require(unresolved.populations == equal && unresolved.lines.size() == 3,
            "Inconsistent SOC ground group");
        unresolved.setBoltzmannPopulations(1.e-12);
        require(unresolved.populations == equal,"Thermal populations split an unresolved SOC group");

        // A deliberately large energy offset hides a resolvable separation
        // between two Kramers pairs if populations use the restored totals.
        auto offset = emptyStates({{0,1,-1,-1.e10},{0,1,1,-1.e10},{1,1,-1,-1.e10},{1,1,1,-1.e10}});
        for (int i = 0; i < 2; ++i) {
            offset.spinOrbit(i,i+2) = std::complex<double>(0.,i ? -2.5e-9 : 2.5e-9);
            offset.spinOrbit(i+2,i) = std::conj(offset.spinOrbit(i,i+2));
        }
        auto precise = InteractSpinStates(offset);
        precise.setBoltzmannPopulations(1.e-10);
        require(std::abs(precise.excitationEnergy(2)-5.e-9) < 1.e-20 &&
            precise.populations == std::vector<double>{.5,.5,0.,0.},
            "Common offset erased a resolved SOC interval");
        precise.totalHartree[2] += 1.;
        require(precise.excitationEnergy(2)==1.,"Stale relative energies after changing totals");
        SpinOrbitResult manual;
        manual.totalHartree = VectorXd::LinSpaced(2,-1.,-.8);
        require(std::abs(manual.excitationEnergy(1)-.2)<1.e-12,"External absolute energies");
        reject<std::invalid_argument>("out-of-range mixed level",[&]{ manual.excitationEnergy(2); });
        reject<std::invalid_argument>("negative emission lower state",[&]{ result.getPhotonRate({-1,2,.1,{}}); });
        reject<std::invalid_argument>("out-of-range absorption upper state",[&]{ result.getAbsorptionWeight({0,8,.1,{}}); });
    }

    Systems::Molecule molecule(const Chemistry::Basis& basis,
        std::initializer_list<std::pair<int,Vector3D<double>>> atoms, int alpha, int beta)
    {
        Systems::Molecule m;
        for (const auto& [z,r] : atoms) {
            const auto* atom = basis.FindAtomByZ(z);
            require(atom != nullptr,"Missing test basis");
            m.atoms.push_back(*atom);
            m.atoms.back().SetPosition(r);
        }
        m.alphaElectrons = alpha;
        m.betaElectrons = beta;
        m.Init();
        return m;
    }

    void solve(HartreeFockAlgorithm& hf, Systems::Molecule& m)
    {
        hf.normalIterAfterDIIS = 0;
        hf.Init(&m);
        hf.Calculate();
        require(hf.converged,"Relativity test HF failed to converge");
    }

    double summedStrength(const SpinOrbitResult& spectrum, int begin, int end)
    {
        double sum = 0.;
        for (const auto& line : spectrum.lines)
            if (line.upperState >= begin && line.upperState < end)
                sum += spectrum.populations[line.lowerState]*line.getDipoleStrength();
        return sum;
    }

    void fockSpaceOracle(const Chemistry::Basis& basis)
    {
        // Two electrons in four spatial orbitals. Use an independent bitset
        // Fock space to check every spin flip and every pair of states.
        using namespace SpinProjectionReference;
        auto mol = molecule(basis,{{1,{}},{1,{1.9,.2,-.4}},{1,{.3,1.8,.7}},{1,{.1,.4,2.1}}},1,1);
        RestrictedHartreeFock hf;
        solve(hf,mol);
        CIRequest req;
        req.stateCount = 0;
        const auto ci = CalculateFCI(hf,req);
        const auto result = CalculateSpinOrbit(hf,ci);
        const auto& block = result.parents;
        require(block.components.size() == 28 && block.spinOrbit.norm() > 1.e-7,
            "Incomplete two-electron FCI manifold");
        const auto ao = CalculateSpinOrbitIntegrals(mol);
        using C = std::complex<double>;
        const C imaginary(0.,1.);
        Eigen::Matrix2cd sigma[3];
        sigma[0] << 0.,1.,1.,0.;
        sigma[1] << 0.,-imaginary,imaginary,0.;
        sigma[2] << 1.,0.,0.,-1.;
        MatrixXcd h = MatrixXcd::Zero(8,8);
        for (int b = 0; b < 3; ++b) {
            const MatrixXd mo = hf.C.transpose()*ao.K[b]*hf.C;
            for (int s = 0; s < 2; ++s) for (int t = 0; t < 2; ++t)
                h.block<4,4>(4*s,4*t) -= imaginary*sigma[b](s,t)*mo;
        }
        h *= fineStructureConstant*fineStructureConstant/4.;
        std::vector<State> vectors;
        for (const auto& component : block.components) {
            State x = State::Zero(256);
            for (int p = 0; p < 4; ++p) for (int q = 0; q < 4; ++q)
                x[(1<<p)|(16<<q)] = ci.coefficients(p+4*q,component.parent);
            if (component.twiceProjection)
                x = spinFlip(x,component.twiceProjection > 0)/std::sqrt(2.);
            vectors.push_back(std::move(x));
        }
        MatrixXcd expected = MatrixXcd::Zero(28,28);
        for (int j = 0; j < 28; ++j) {
            Eigen::VectorXcd y = Eigen::VectorXcd::Zero(256);
            for (int p = 0; p < 8; ++p) for (int q = 0; q < 8; ++q)
                y += h(p,q)*act(act(vectors[j],q,false),p,true);
            for (int i = 0; i < 28; ++i) expected(i,j) = vectors[i].dot(y);
        }
        require((expected-block.spinOrbit).norm() < 1.e-12,"SOC vs explicit Fock-space matrix");
        const auto& pos = hf.GetMomentMatrix();
        const MatrixXd r = hf.C.transpose()*pos.matrixZ*hf.C;
        const double nuclear = hf.GetNuclearMoment().Z;
        for (int i = 0; i < 28; ++i) for (int j = 0; j < 28; ++j)
            require(std::abs(block.dipoles[2](i,j)-dipole(vectors[i],vectors[j],r)-
                (i == j ? nuclear : 0.)) < 1.e-11,"All-pair FCI dipoles vs explicit Fock space");
    }

    void ciTests(const Chemistry::Basis& basis)
    {
        // Full CI of one electron. All three p orbitals must survive even
        // when the parent window ends at the first one.
        auto m = primitive("SP",1.);
        UnrestrictedHartreeFock uhf;
        uhf.addAsymmetry = false;
        solve(uhf,m);
        const auto atom = CalculateSpinOrbit(uhf,PostHFMethod::FCI,{},2);
        const double zeta = .5*fineStructureConstant*fineStructureConstant*2.127692162141;
        require(atom.totalHartree.size() == 8 && atom.parentWeights.rows() == 4 &&
            std::abs(atom.totalHartree[4]-atom.totalHartree[2]-1.5*zeta) < 1.e-12 &&
            std::abs(summedStrength(atom,2,4)-.25) < 1.e-11 &&
            std::abs(summedStrength(atom,4,8)-.5) < 1.e-11, "FCI p1 splitting or strengths");
        CIRequest req;
        req.stateCount = 0;
        auto roots = CalculateFCI(uhf,req);
        MatrixXd rotate(3,3);
        rotate << .6,.8,0.,-.8,.6,0.,0.,0.,-1.;
        roots.coefficients.rightCols(3) = (roots.coefficients.rightCols(3)*rotate).eval();
        const auto rotated = CalculateSpinOrbit(uhf,roots);
        require((atom.totalHartree-rotated.totalHartree).norm() < 1.e-12 &&
            std::abs(summedStrength(rotated,4,8)-.5) < 1.e-11, "SOC depends on degenerate basis");
        SpinOrbitOptions small;
        small.workspaceBytes = 32;
        reject<std::length_error>("raw CI parents exceeding SOC budget",[&]{ CalculateSpinOrbit(uhf,roots,small); });
        small.workspaceBytes = 8192;
        reject<std::length_error>("FCI expansion exceeding SOC budget",
            [&]{ CalculateSpinOrbit(uhf,PostHFMethod::FCI,{},2,small); });
        auto sodium = molecule(basis,{{11,{}}},6,5);
        uhf.enforceAtomicSymmetry = true;
        solve(uhf,sodium);
        reject<std::invalid_argument>("foreign CI reference",[&]{ CalculateSpinOrbit(uhf,roots); });
        CISettings cas;
        cas.inactive = {0,1,2,3,4};
        cas.active = {5,6,7,8};
        const auto na = CalculateSpinOrbit(uhf,PostHFMethod::CASCI,cas,2);
        const auto& e = na.totalHartree;
        require(e.size() == 8 && std::abs(e[2]-e[3]) < 1.e-9 && std::abs(e[4]-e[7]) < 1.e-9 &&
            e[4] > e[2]+1.e-8 && summedStrength(na,2,4) > 1.e-6 &&
            std::abs(summedStrength(na,4,8)/summedStrength(na,2,4)-2.) < 1.e-6,
            "Na CAS(1,4) fine structure");
        require(std::abs(e[0]+159.6674462251556) < 1.e-8 &&
            std::abs((e[4]-e[2])*Spectral::wavenumberPerHartree-447.2939979892563) < 1.e-5,
            "Na bare-charge splitting vs PySCF");
        std::cout << "Na STO-3G CAS(1,4) bare-charge 3p splitting "
                  << (e[4]-e[2])*Spectral::wavenumberPerHartree << " cm^-1\n";

        auto h2 = molecule(basis,{{1,{}},{1,{0.,0.,1.4}}},1,1);
        RestrictedHartreeFock rhf;
        solve(rhf,h2);
        cas.inactive.clear();
        cas.active = {0,1};
        const auto levels = CalculateSpinOrbit(rhf,PostHFMethod::CASSCF,cas,0);
        double sum = 0.;
        for (const auto& line : levels.lines) sum += levels.getAbsorptionWeight(line);
        require(levels.totalHartree.size() == 6 && std::abs(sum-.868139037965) < 1.e-9 &&
            levels.parents.spinOrbit.norm() < 1.e-12, "CASSCF triplet ladders or H2 strength");
    }

    void compareCISParents(const RestrictedHartreeFock& hf,int perSpin,int expected,
        double clusterHartree = 1.e-8)
    {
        using Spectral::CISAlgorithm;
        SpinOrbitOptions options;
        options.cisRootsPerSpin = perSpin;
        options.clusterHartree = clusterHartree;
        options.cisAlgorithm = CISAlgorithm::Dense;
        const auto all = CalculateCISSpinOrbit(hf,options);
        options.cisAlgorithm = CISAlgorithm::Davidson;
        const auto low = CalculateCISSpinOrbit(hf,options);
        require(all.singletAlgorithm == CISAlgorithm::Dense && all.tripletAlgorithm == CISAlgorithm::Dense &&
            low.singletAlgorithm == CISAlgorithm::Davidson && low.tripletAlgorithm == CISAlgorithm::Davidson &&
            low.totalHartree.size()==expected && all.totalHartree.size()==expected &&
            (low.totalHartree-all.totalHartree).cwiseAbs().maxCoeff()<1.e-9,
            "CIS SOC iterative parent selection, multiplicity or energy");
        for (int i=0;i<expected;++i) {
            const auto& a=all.parents.components[i];
            const auto& b=low.parents.components[i];
            require(a.parent==b.parent && a.twiceSpin==b.twiceSpin &&
                a.twiceProjection==b.twiceProjection && std::abs(a.totalHartree-b.totalHartree)<1.e-9,
                "Davidson CIS SOC lost a spin component");
        }
        // Eigensolvers may choose different axes in a degenerate multiplet.
        for (int i=1;i<expected;) {
            int j=i+1;
            while(j<expected && all.excitationEnergy(j)-all.excitationEnergy(j-1)<1.e-8) ++j;
            require(std::abs(summedStrength(all,i,j)-summedStrength(low,i,j)) < 1.e-8,
                "CIS SOC multiplet strength differs between solvers");
            i=j;
        }
        options.workspaceBytes=low.workspaceEstimate-1;
        reject<std::length_error>("Davidson CIS SOC workspace",[&]{ CalculateCISSpinOrbit(hf,options); });
    }

    void cisTests(const Chemistry::Basis& basis)
    {
        using Spectral::CISAlgorithm;
        // Full CI for this basis overflows a 64-bit index, while restricted
        // CIS needs only 324 spatial excitations.
        const auto space = RelativityDetail::cisSpace(36,18);
        require(space.active.size()==36 && space.active.back()==35 && space.nBeta==18,
            "CIS orbital indexing depends on full CI dimension");
        reject<std::length_error>("overflowed FCI dimension",[]{ CIDimension(36,18,18); });
        auto mol = molecule(basis,{{8,{}},{1,{1.44,.15,1.05}},{1,{-1.36,-.1,1.18}}},5,5);
        RestrictedHartreeFock rhf;
        solve(rhf,mol);
        RestrictedConfigurationIInteractionSingles cis(&rhf);
        require(cis.Init(),"CIS initialization");
        const auto triplet=cis.getSpinAdaptedCISTriplet();
        const auto low=cis.tripletRoots({3,0.,CISAlgorithm::Davidson});
        Eigen::SelfAdjointEigenSolver<MatrixXd> dense(triplet);
        require(low.algorithm==CISAlgorithm::Davidson && low.channel==CISRoots::Channel::Triplet &&
            low.eigenvalues().isApprox(dense.eigenvalues().head(3),1.e-10) &&
            (triplet*low.eigenvectors()-low.eigenvectors()*low.eigenvalues().asDiagonal()).norm()<1.e-9,
            "Triplet CIS Davidson eigenvalues or residual");
        compareCISParents(rhf,2,9);
        // Be's three spatial P partners each carry three triplet projections.
        // Roundoff must not split them even at a zero cluster tolerance.
        auto atom=molecule(basis,{{4,{}}},2,2);
        RestrictedHartreeFock be;
        be.enforceAtomicSymmetry=true;
        be.alpha=.3;
        be.initGuess=0.;
        solve(be,atom);
        compareCISParents(be,1,13,0.);
        SpinOrbitOptions partial;
        partial.cisAlgorithm=CISAlgorithm::Davidson;
        partial.cisRootsPerSpin=1;
        // Put exactly one spin channel on an inclusive spacing boundary.
        // Its partner must survive without also enlarging the other series.
        const auto singlets=cis.singletRoots({});
        const double ds=singlets.eigenvalues()[1]-singlets.eigenvalues()[0];
        const double dt=dense.eigenvalues()[1]-dense.eigenvalues()[0];
        auto boundary=partial;
        boundary.clusterHartree=(std::min)(ds,dt);
        const auto edge=CalculateCISSpinOrbit(rhf,boundary);
        int singles=0, triplets=0;
        for (const auto& c : edge.parents.components)
            if (c.parent && !c.twiceProjection) (c.twiceSpin ? triplets : singles)++;
        require(ds<dt ? (singles>=2 && triplets==1) : (triplets>=2 && singles==1),
            "CIS SOC guard did not complete just the boundary spin channel");
        rhf.terminate=true;
        reject<std::runtime_error>("cancelled triplet Davidson",[&]{ cis.tripletRoots({2,0.,CISAlgorithm::Davidson}); });
        reject<std::runtime_error>("cancelled Davidson CIS SOC",[&]{ CalculateCISSpinOrbit(rhf,partial); });
        rhf.terminate=false;
        auto stretched=molecule(basis,{{1,{}},{1,{0.,0.,4.}}},1,1);
        // Add two virtual orbitals so both the lowest parent and its guard
        // fit in a partial Davidson solve instead of falling back to dense.
        for (auto& center : stretched.atoms) {
            center.AddShell("S");
            auto& shell = center.shells.back();
            shell.AddGaussians(.1);
            shell.Normalize();
        }
        stretched.Init();
        RestrictedHartreeFock h2;
        solve(h2,stretched);
        RestrictedConfigurationIInteractionSingles unstable(&h2);
        require(unstable.Init(),"Stretched H2 CIS initialization");
        const auto signedRoots=unstable.tripletRoots({2,0.,CISAlgorithm::Davidson});
        require(signedRoots.algorithm==CISAlgorithm::Davidson && signedRoots.eigenvalues()[0]<0. &&
            std::abs(signedRoots.eigenvalues()[0]-unstable.tripletRoots({}).eigenvalues()[0])<1.e-10,
            "Triplet stability analysis must retain signed roots");
        reject<std::runtime_error>("unstable triplet CIS SOC",[&]{ CalculateCISSpinOrbit(h2,partial); });
        // Both AO caching modes share the packed MO block. Charging a full
        // spin-orbital tensor here alone would exceed this entire budget.
        auto limited = partial;
        limited.workspaceBytes = 288*1024;
        const auto packed = CalculateCISSpinOrbit(rhf,limited);
        RestrictedHartreeFock lowMemory;
        lowMemory.integralsRepository.SetUseLotsOfMemory(false);
        solve(lowMemory,mol);
        const auto uncached = CalculateCISSpinOrbit(lowMemory,limited);
        require(packed.totalHartree.size()==5 && packed.singletAlgorithm==CISAlgorithm::Davidson &&
            packed.tripletAlgorithm==CISAlgorithm::Davidson && packed.workspaceEstimate<=limited.workspaceBytes &&
            packed.workspaceEstimate==uncached.workspaceEstimate &&
            packed.totalHartree.isApprox(uncached.totalHartree,1.e-10),
            "CIS SOC workspace depends on AO cache settings or duplicate spin tensors");
        const auto reference = cis.getSingletCISSpectrum();
        SpinOrbitOptions off;
        off.charge = SpinOrbitCharge::Effective;
        off.effectiveZ = {{1,0.},{8,0.}};
        off.source = "Zero-coupling control";
        const auto control = CalculateCISSpinOrbit(rhf,off);
        require(control.totalHartree.size() == 41 && control.parents.spinOrbit.norm() == 0.,
            "CIS multiplet count or zero-coupling control");
        for (const auto& target : reference.transitions) {
            double f = 0.;
            for (const auto& line : control.lines)
                if (std::abs(line.energy-target.energy) < 1.e-10) f += control.getAbsorptionWeight(line);
            require(std::abs(f-target.getOscillatorStrength()) < 1.e-10,"CIS singlet strength at zero SOC");
        }
        const auto mixed = CalculateCISSpinOrbit(rhf);
        partial.clusterHartree=1.e4;
        const auto complete=CalculateCISSpinOrbit(rhf,partial);
        require(complete.singletAlgorithm==CISAlgorithm::Dense && complete.tripletAlgorithm==CISAlgorithm::Dense &&
            complete.totalHartree.isApprox(mixed.totalHartree,1.e-11),
            "CIS SOC must switch to dense when a cluster covers the whole space");
        const auto& states = mixed.parents;
        require(states.spinOrbit.norm() > 1.e-8 && mixed.hermiticityResidual < 1.e-11 &&
            (mixed.parentWeights.colwise().sum().array()-1.).abs().maxCoeff() < 1.e-11,
            "CIS spin-orbit interaction");
        bool borrowed = false;
        for (const auto& line : mixed.lines)
            if (!line.lowerState && mixed.parentWeights.col(line.upperState).tail(10).sum() > .99 &&
                line.getOscillatorStrength() > 1.e-15) borrowed = true;
        require(borrowed,"No singlet intensity borrowed by water triplets");
        auto budget = off;
        budget.workspaceBytes = control.workspaceEstimate-1;
        reject<std::length_error>("CIS exceeding SOC budget",[&]{ CalculateCISSpinOrbit(rhf,budget); });
        budget.cisRootsPerSpin = 1;
        const auto truncated = CalculateCISSpinOrbit(rhf,budget);
        require(truncated.totalHartree.size()==5 && truncated.workspaceEstimate < budget.workspaceBytes,
            "CIS spin-complete truncation under a workspace bound");
        const auto moment = rhf.GetMoment();
        require(std::abs(states.dipoles[0](0,0)-moment.X) < 1.e-9 &&
            std::abs(states.dipoles[1](0,0)-moment.Y) < 1.e-9 &&
            std::abs(states.dipoles[2](0,0)-moment.Z) < 1.e-9,"CIS permanent dipole");
        mol.atoms.back().SetPosition({-1.3,-.1,1.18});
        reject<std::invalid_argument>("stale CIS geometry",[&]{ CalculateCISSpinOrbit(rhf); });
        mol.atoms.back().SetPosition({-1.36,-.1,1.18});
        rhf.GetMomentMatrix().matrixY.resize(1,1);
        reject<std::invalid_argument>("wrong CIS dipole dimensions",[&]{ CalculateCISSpinOrbit(rhf); });
    }

    void scalarTests(const Chemistry::Basis& basis)
    {
        UnrestrictedHartreeFock uhf;
        uhf.addAsymmetry = false;
        constexpr double a2 = fineStructureConstant*fineStructureConstant;
        const double pi = std::acos(-1.);
        for (double exponent : {.45,1.,3.}) {
            auto m = primitive("S",exponent);
            solve(uhf,m);
            const auto one = CalculateScalarCorrection(uhf);
            const auto ci = CalculateFCI(uhf);
            const auto correlated = CalculateScalarCorrection(uhf,ci,0);
            require(std::abs(one.massVelocity+15.*a2*exponent*exponent/8.) < 1.e-12 &&
                std::abs(one.darwin-.5*pi*a2*std::pow(2.*exponent/pi,1.5)) < 1.e-12 &&
                std::abs(correlated.darwin-one.darwin) < 1.e-12 &&
                std::abs(correlated.massVelocity-one.massVelocity) < 1.e-12 &&
                one.parentHartree == uhf.GetTotalEnergy(), "One-electron mass-velocity or Darwin value");
            reject<std::invalid_argument>("invalid scalar CI root",[&]{ CalculateScalarCorrection(uhf,ci,1); });
        }
        auto tight = primitive("S",1000.);
        // Altering the contraction scale after primitive normalization but
        // before SCF must have no effect on a normalized expectation value.
        tight.atoms[0].shells[0].basisFunctions[0].gaussianOrbitals[0].coefficient *= .5;
        solve(uhf,tight);
        const auto scaled = CalculateScalarCorrection(uhf);
        require(std::abs(scaled.massVelocity+15.*a2*1.e6/8.) < 1.e-10 &&
            std::abs(scaled.darwin-.5*pi*a2*std::pow(2000./pi,1.5)) < 1.e-11,
            "Tight primitive or user-adjusted contraction changed scalar expectation");
        auto p = primitive("SP",1.);
        solve(uhf,p);
        CIRequest req;
        req.stateCount = 0;
        const auto roots = CalculateFCI(uhf,req);
        for (int j = 1; j <= 3; ++j) {
            const auto correction = CalculateScalarCorrection(uhf,roots,j);
            require(std::abs(correction.darwin) < 1.e-13 &&
                std::abs(correction.massVelocity+35.*a2/8.) < 1.e-12, "Degenerate scalar p shell");
        }
        // Synthetic same-spin near-degenerate model. Rotate s into p in
        // a known one-electron frame so the scalar interaction is nontrivial.
        auto chain = roots;
        const Eigen::Vector3d radial(1./3.,2./3.,2./3.);
        Eigen::Matrix3d rotate;
        rotate << 1.,2.,2., 2.,1.,-2., -2.,2.,-1.;
        rotate /= 3.;
        chain.coefficients.leftCols(3)=roots.coefficients.leftCols(3)*rotate;
        chain.totalHartree.head(3) << 0.,7.e-9,14.e-9;
        const double sTerm = -15.*a2/8.+.5*pi*a2*std::pow(2./pi,1.5), pTerm = -35.*a2/8.;
        Eigen::Matrix3d model = (sTerm-pTerm)*radial*radial.transpose();
        model.diagonal().array() += pTerm+chain.totalHartree.head(3).array();
        const auto expected = model.selfadjointView<Eigen::Lower>().eigenvalues();
        for (int j=0; j<3; ++j)
            require(std::abs(CalculateScalarCorrection(uhf,chain,j).totalHartree()-expected[j]) < 1.e-12,
                "Overlapping scalar CI groups");
        chain.spinSquared[1]=0.;
        reject<std::invalid_argument>("invalid scalar CI spin",[&]{ CalculateScalarCorrection(uhf,chain,1); });
        auto mol = molecule(basis,{{3,{}},{1,{0.,0.,3.}}},2,2);
        RestrictedHartreeFock rhf;
        solve(rhf,mol);
        const auto closed = CalculateScalarCorrection(rhf);
        require(std::abs(closed.massVelocity+.00244277999970679) < 1.e-11 &&
            std::abs(closed.darwin-.00206205785881122) < 1.e-11,
            "LiH scalar terms vs PySCF");
        solve(uhf,mol);
        const auto unrestricted = CalculateScalarCorrection(uhf);
        req.space = {{0},{1},{2,3,4,5},1,1};
        const auto frozen = CalculateCASCI(rhf,req);
        const auto determinant = CalculateScalarCorrection(rhf,frozen,0);
        require(std::abs(unrestricted.massVelocity-closed.massVelocity) < 1.e-10 &&
            std::abs(unrestricted.darwin-closed.darwin) < 1.e-10 &&
            std::abs(determinant.massVelocity-closed.massVelocity) < 1.e-10 &&
            std::abs(determinant.darwin-closed.darwin) < 1.e-10 &&
            std::abs(closed.totalHartree()-closed.parentHartree-closed.correction()) < 1.e-12,
            "Inactive pairs or HF scalar closed-shell limit");
        auto corrupt = rhf.DensityMatrix;
        rhf.DensityMatrix += .1*(rhf.C.col(2)*rhf.C.col(2).transpose() -
            rhf.C.col(1)*rhf.C.col(1).transpose());
        reject<std::invalid_argument>("inconsistent RHF density",[&]{ CalculateScalarCorrection(rhf); });
        rhf.DensityMatrix=corrupt;
        mol.atoms.back().SetPosition({0.,0.,3.1});
        reject<std::invalid_argument>("stale scalar geometry",[&]{ CalculateScalarCorrection(rhf); });
        mol.atoms.back().SetPosition({0.,0.,3.});
        rhf.GetOverlapMatrix().matrix.resize(1,1);
        reject<std::invalid_argument>("wrong scalar overlap dimensions",[&]{ CalculateScalarCorrection(rhf); });
        rhf.terminate = true;
        reject<std::runtime_error>("cancelled scalar calculation",[&]{ CalculateScalarCorrection(rhf); });
    }
}

void runRelativityTests(const std::filesystem::path& sto)
{
    integralTests();
    std::cout << "R1 signed one-electron SOC integrals passed\n";
    interactionTests();
    std::cout << "R2 complex state interaction and resolved strengths passed\n";
    Chemistry::Basis basis;
    basis.Load(sto.string());
    ciTests(basis);
    fockSpaceOracle(basis);
    cisTests(basis);
    std::cout << "R2 CI and CIS multiplets passed\n";
    scalarTests(basis);
    std::cout << "R3 mass-velocity and Darwin corrections passed\n";
}
