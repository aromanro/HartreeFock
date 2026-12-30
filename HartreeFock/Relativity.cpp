#include "RelativityDetail.h"
#include "GaussianDerivatives.h"
#include "CIDetail.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace HartreeFock {
    using Eigen::MatrixXd;
    using Eigen::VectorXd;

    Spectral::SpectrumReference RelativityDetail::validateReference(
        const HartreeFockAlgorithm& hf, std::size_t limit)
    {
        CI::check(&hf.terminate);
        const int n = hf.numberOfOrbitals;
        const auto now = Spectral::ElectronicSpectrum::captureReference(hf);
        const auto* mol = hf.integralsRepository.getMolecule();
        const int cart = mol->CartesianCount();
        CI::checkedBytes(64.*cart*cart,limit);
        const auto& r = hf.GetMomentMatrix();
        const auto& s = hf.GetOverlapMatrix().matrix;
        if (mol->CountNumberOfContractedGaussians() != unsigned(n) ||
            std::count(now.occupiedAlpha.begin(),now.occupiedAlpha.end(),true) != mol->alphaElectrons ||
            std::count(now.occupiedBeta.begin(),now.occupiedBeta.end(),true) != mol->betaElectrons)
            throw std::invalid_argument("HF basis or spin populations no longer match the molecule");
        for (const auto* a : {&s,&hf.h,&r.matrix,&r.matrixY,&r.matrixZ})
            if (a->rows() != n || a->cols() != n || !a->allFinite() ||
                !a->isApprox(a->transpose(),1.e-10))
                throw std::invalid_argument("Invalid AO matrices for relativistic correction");

        // The solver holds a mutable molecule. Check diagonal integrals at
        // the live centers before combining cached AOs with new operators.
        Deriv::BasisDerivatives kernel(*mol);
        const auto& field = mol->ElectricField;
        const MatrixXd t = mol->spherical ? mol->CartesianTransform() : MatrixXd{};
        int i = 0;
        for (const auto& atom : mol->atoms) {
            const int end = i+atom.CountNumberOfContractedGaussians(mol->spherical);
            for (; i<end; ++i) {
                CI::check(&hf.terminate);
                // Only Cartesian components of this AO enter its diagonal.
                double overlap = 0., core = 0.;
                auto add = [&](int j,int k,double weight) {
                    const auto pair = kernel.pair(j,k,false);
                    overlap += weight*pair.overlap.value;
                    core += weight*pair.core.value;
                };
                if (!mol->spherical) add(i,i,1.);
                else for (int j=0; j<cart; ++j) if (t(j,i))
                    for (int k=0; k<=j; ++k) if (t(k,i))
                        add(j,k,(j==k ? 1. : 2.)*t(j,i)*t(k,i));
                const auto& center = atom.position;
                core += overlap*(field*center);
                auto close = [](double a,double b) {
                    return std::abs(a-b) <= 1.e-9*(1.+std::abs(a));
                };
                if (!close(s(i,i),overlap) || !close(hf.h(i,i),core) ||
                    !close(r.matrix(i,i),center.X*overlap) ||
                    !close(r.matrixY(i,i),center.Y*overlap) ||
                    !close(r.matrixZ(i,i),center.Z*overlap))
                    throw std::invalid_argument("Geometry or basis changed since HF initialization");
            }
        }

        auto channel = [&](const MatrixXd& c,const MatrixXd& density,
                           const std::vector<bool>& mask,unsigned electrons,double occupancy) {
            if (c.rows()!=n || c.cols()!=n || !c.allFinite() ||
                density.rows()!=n || density.cols()!=n || !density.allFinite() ||
                !(c.transpose()*s*c).isIdentity(1.e-7))
                throw std::invalid_argument("Invalid reference orbitals or density");
            MatrixXd occupied(n,electrons);
            int j = 0;
            for (int p = 0; p < n; ++p) if (mask[p]) occupied.col(j++)=c.col(p);
            const MatrixXd expected = occupancy*occupied*occupied.transpose();
            if (!((expected-density).norm() <= 1.e-7*(1.+expected.norm())))
                throw std::invalid_argument("Inconsistent HF density and occupations");
        };
        if (const auto* rhf = dynamic_cast<const RestrictedHartreeFock*>(&hf)) {
            channel(rhf->C,rhf->DensityMatrix,now.occupiedAlpha,mol->alphaElectrons,2.);
        } else if (const auto* uhf = dynamic_cast<const UnrestrictedHartreeFock*>(&hf)) {
            channel(uhf->Cplus,uhf->DensityMatrixPlus,now.occupiedAlpha,mol->alphaElectrons,1.);
            channel(uhf->Cminus,uhf->DensityMatrixMinus,now.occupiedBeta,mol->betaElectrons,1.);
        }
        return now;
    }

    int RelativityDetail::twiceSpin(double ss, const ActiveSpace& s)
    {
        const int k = static_cast<int>(s.active.size()), ne = s.nAlpha+s.nBeta;
        if (!(ss >= -1.e-8 && ss <= .25*ne*(ne+2.)+1.e-8))
            throw std::invalid_argument("Invalid spin eigenvalue");
        const int t = static_cast<int>(std::round(std::sqrt(1.+4.*ss)-1.));
        if (t < std::abs(s.nAlpha-s.nBeta) || t > (std::min)(ne,2*k-ne) ||
            (ne-t)%2 || std::abs(ss-.25*t*(t+2.)) > 1.e-7)
            throw std::invalid_argument("Spin-contaminated CI parent");
        return t;
    }

    void RelativityDetail::validateParent(const HartreeFockAlgorithm& hf, const CIResult& result,
        std::size_t limit)
    {
        const auto now = validateReference(hf,limit);
        const auto& ref = result.spectrum.reference;
        if (ref.type != now.type || ref.energyHartree != now.energyHartree ||
            ref.occupiedAlpha != now.occupiedAlpha || ref.occupiedBeta != now.occupiedBeta ||
            ref.geometry.size() != now.geometry.size() || result.aoIntegrals.expired() ||
            result.aoIntegrals.lock() != hf.integralsRepository.GetSpatialIntegrals().identity().lock() ||
            result.aoSignature != CI::aoSignature(hf))
            throw std::invalid_argument("Relativistic corrections require the original CI reference");
        for (std::size_t i = 0; i < ref.geometry.size(); ++i) {
            const auto& a = ref.geometry[i];
            const auto& b = now.geometry[i];
            if (a.Z != b.Z || a.positionBohr.X != b.positionBohr.X ||
                a.positionBohr.Y != b.positionBohr.Y || a.positionBohr.Z != b.positionBohr.Z)
                throw std::invalid_argument("The geometry changed after the CI calculation");
        }
        const auto* mol = hf.integralsRepository.getMolecule();
        const auto& s = result.space;
        ValidateActiveSpace(s,hf.numberOfOrbitals,mol->alphaElectrons,mol->betaElectrons);
        const auto& c = result.coefficients;
        const auto dim = CIDimension(static_cast<int>(s.active.size()),s.nAlpha,s.nBeta);
        if (!c.cols() || c.cols() > c.rows() || c.cols() > (std::numeric_limits<int>::max)() ||
            !result.orbitalsAO.size() || dim != std::size_t(c.rows()) ||
            c.cols() != result.totalHartree.size() || c.cols() != result.spinSquared.size() ||
            !c.allFinite() || !result.totalHartree.allFinite() || !result.spinSquared.allFinite())
            throw std::invalid_argument("Invalid CI parent dimensions or values for relativistic corrections");
        if (c.cols() != result.residualNorm.size() || !result.residualNorm.allFinite() ||
            result.residualNorm.minCoeff() < 0. || result.residualNorm.maxCoeff() > 1.e-7)
            throw std::invalid_argument("Missing or inaccurate CI residuals for relativistic corrections");
        CI::startingOrbitals(hf,result.orbitalsAO);
        for (Eigen::Index i = 0; i < c.cols(); ++i) {
            CI::check(&hf.terminate);
            twiceSpin(result.spinSquared[i],s);
            if (std::abs(c.col(i).squaredNorm()-1.) > 1.e-9 ||
                (i && (c.leftCols(i).transpose()*c.col(i)).norm() > 1.e-8))
                throw std::invalid_argument("CI parent states must be orthonormal");
        }
    }

    void RelativityDetail::selectCharges(const Systems::Molecule& molecule,
        const SpinOrbitOptions& options, SpinOrbitIntegrals& out)
    {
        out.charges.clear();
        const bool screened = options.charge == SpinOrbitCharge::Effective;
        if (screened) {
            if (options.source.find_first_not_of(" \t\r\n") == std::string::npos)
                throw std::invalid_argument("Specify the source of the effective spin-orbit charges");
            out.source = options.source;
        } else {
            if (options.charge != SpinOrbitCharge::Nuclear || !options.effectiveZ.empty())
                throw std::invalid_argument("Select effective charge mode to provide spin-orbit charges");
            out.source = "Bare nuclear charges";
        }
        for (const auto& atom : molecule.atoms) {
            double z = atom.Z;
            if (screened) {
                const auto it = options.effectiveZ.find(atom.Z);
                if (it == options.effectiveZ.end() || !(it->second >= 0.) || !std::isfinite(it->second))
                    throw std::invalid_argument("Missing or invalid effective spin-orbit charge for Z=" +
                        std::to_string(atom.Z));
                z = it->second;
            }
            out.charges.push_back(z);
        }
    }

    SpinOrbitIntegrals CalculateSpinOrbitIntegrals(const Systems::Molecule& molecule,
        const SpinOrbitOptions& options, const std::atomic_bool* cancel)
    {
        CI::check(cancel);
        const int n = molecule.CartesianCount();
        if (n <= 0 || molecule.atoms.empty() ||
            molecule.atoms.size() > std::size_t((std::numeric_limits<int>::max)()/3))
            throw std::invalid_argument("Spin-orbit integrals require a nonempty basis");
        CI::checkedBytes(8.*((molecule.spherical ? 6. : 5.)*n*n+molecule.atoms.size()), options.workspaceBytes ?
            options.workspaceBytes : CIWorkspaceLimit({}));
        SpinOrbitIntegrals out;
        RelativityDetail::selectCharges(molecule,options,out);
        for (auto& axis : out.K) axis = MatrixXd::Zero(n,n);
        Deriv::BasisDerivatives integrals(molecule);
        // Integration by parts converts r/r^3 cross grad into two AO gradients
        // with a positive unit potential. The two center-derivative signs cancel.
        // Evaluate both orders independently before projecting out roundoff.
        for (int a = 0; a < static_cast<int>(out.charges.size()); ++a) {
            if (!out.charges[a]) continue;
            for (int mu = 0; mu < n; ++mu) {
                CI::check(cancel);
                for (int nu = 0; nu < n; ++nu)
                    for (int b = 0; b < 3; ++b) {
                        const int i = (b+1)%3, j = (b+2)%3;
                        out.K[b](mu,nu) += out.charges[a] *
                            (integrals.coulomb(mu,nu,a,i,j) - integrals.coulomb(mu,nu,a,j,i));
                    }
            }
        }
        const MatrixXd t = molecule.spherical ? molecule.CartesianTransform() : MatrixXd{};
        for (auto& axis : out.K) {
            if (molecule.spherical) axis = (t.transpose()*axis*t).eval();
            const double norm = axis.norm();
            const double skew = (axis + axis.transpose()).norm() / (std::max)(1.,norm);
            if (!std::isfinite(norm) || !(skew <= 1.e-11))
                throw std::runtime_error("Spin-orbit integral lost skew symmetry");
            out.skewResidual = (std::max)(out.skewResidual,skew);
            axis = (.5*(axis-axis.transpose())).eval();
        }
        CI::check(cancel);
        return out;
    }

    namespace {
        struct ScalarOperators {
            MatrixXd massVelocity, darwin;
        };

        // Use the same primitive weights as the integral routines. The
        // plotting operator caches coefficient*normalization at Normalize()
        // and can be stale for user-adjusted contractions.
        double aoValue(const Orbitals::ContractedGaussianOrbital& chi,const Vector3D<double>& center)
        {
            const auto r = center-chi.center;
            const auto& q = chi.angularMomentum;
            double radial = 0.;
            for (const auto& g : chi.gaussianOrbitals)
                radial += g.normalizationFactor*g.coefficient*std::exp(-g.alpha*(r*r));
            return radial*std::pow(r.X,q.l)*std::pow(r.Y,q.m)*std::pow(r.Z,q.n);
        }

        ScalarOperators scalarOperators(const HartreeFockAlgorithm& hf)
        {
            CI::check(&hf.terminate);
            const auto* mol = hf.integralsRepository.getMolecule();
            if (!hf.converged || !std::isfinite(hf.GetTotalEnergy()) || !mol || hf.numberOfOrbitals <= 0 ||
                mol->CountNumberOfContractedGaussians() != static_cast<unsigned int>(hf.numberOfOrbitals))
                throw std::invalid_argument("Scalar corrections require a converged all-electron reference");
            const int n = mol->CartesianCount();
            CI::checkedBytes(64.*n*n,CIWorkspaceLimit({}));
            Deriv::BasisDerivatives integrals(*mol);
            constexpr double a2 = fineStructureConstant*fineStructureConstant;
            ScalarOperators ao{MatrixXd(n,n),MatrixXd::Zero(n,n)};
            for (int i = 0; i < n; ++i) {
                CI::check(&hf.terminate);
                for (int j = 0; j <= i; ++j)
                    ao.massVelocity(i,j) = ao.massVelocity(j,i) = -a2/8.*integrals.laplacian(i,j);
            }
            // Contact density at each nucleus.
            VectorXd values(n);
            for (const auto& nucleus : mol->atoms) {
                CI::check(&hf.terminate);
                int i = 0;
                for (const auto& atom : mol->atoms) for (const auto& shell : atom.shells)
                    for (const auto& chi : shell.basisFunctions) values[i++] = aoValue(chi,nucleus.position);
                ao.darwin.noalias() += (.5*std::acos(-1.)*a2*nucleus.Z)*values*values.transpose();
            }
            if (mol->spherical) {
                const MatrixXd t = mol->CartesianTransform();
                ao.massVelocity = (t.transpose()*ao.massVelocity*t).eval();
                ao.darwin = (t.transpose()*ao.darwin*t).eval();
            }
            if (!ao.massVelocity.allFinite() || !ao.darwin.allFinite())
                throw std::runtime_error("Non-finite scalar relativistic operator");
            return ao;
        }

        double traceProduct(const MatrixXd& a, const MatrixXd& b)
        {
            return (a.array()*b.array()).sum();
        }

        ScalarCorrection checked(ScalarCorrection correction)
        {
            if (!std::isfinite(correction.totalHartree()))
                throw std::runtime_error("Non-finite scalar relativistic correction");
            return correction;
        }
    }

    ScalarCorrection CalculateScalarCorrection(const HartreeFockAlgorithm& hf)
    {
        RelativityDetail::validateReference(hf,CIWorkspaceLimit({}));
        const auto ao = scalarOperators(hf);
        MatrixXd density;
        if (const auto* rhf = dynamic_cast<const RestrictedHartreeFock*>(&hf)) {
            density = rhf->DensityMatrix;
        } else if (const auto* uhf = dynamic_cast<const UnrestrictedHartreeFock*>(&hf)) {
            density = uhf->DensityMatrixPlus+uhf->DensityMatrixMinus;
        } else throw std::invalid_argument("Only RHF and UHF densities are supported");
        const auto* mol = hf.integralsRepository.getMolecule();
        if (!density.allFinite() || !density.isApprox(density.transpose(),1.e-9) ||
            !(std::abs(traceProduct(density,hf.GetOverlapMatrix().matrix)-mol->ElectronsNumber()) <= 1.e-6))
            throw std::invalid_argument("Invalid density for scalar correction");
        return checked({hf.GetTotalEnergy(),traceProduct(ao.massVelocity,density),
            traceProduct(ao.darwin,density)});
    }

    ScalarCorrection CalculateScalarCorrection(const HartreeFockAlgorithm& hf,
        const CIResult& result, int root)
    {
        RelativityDetail::validateParent(hf,result,CIWorkspaceLimit({}));
        if (root < 0 || root >= result.totalHartree.size())
            throw std::invalid_argument("Invalid scalar correction root");
        const auto& s = result.space;
        const auto& c = result.orbitalsAO;
        const auto& energy = result.totalHartree;
        // A scalar operator preserves total spin. For degenerate parents the
        // diagonal matrix elements alone depend on the CI eigenvector frame.
        // Group by adjacent gaps so three close states cannot give three
        // different, overlapping model spaces depending on the selected root.
        std::vector<int> sameSpin;
        const int spin = RelativityDetail::twiceSpin(result.spinSquared[root],s);
        for (int i = 0; i < energy.size(); ++i)
            if (RelativityDetail::twiceSpin(result.spinSquared[i],s) == spin) sameSpin.push_back(i);
        std::stable_sort(sameSpin.begin(),sameSpin.end(),[&](int a,int b) { return energy[a]<energy[b]; });
        auto first = std::find(sameSpin.begin(),sameSpin.end(),root), last = first+1;
        while (first != sameSpin.begin() && energy[*first]-energy[first[-1]] <= 1.e-8) --first;
        while (last != sameSpin.end() && energy[*last]-energy[last[-1]] <= 1.e-8) ++last;
        const std::vector<int> block(first,last);
        const int branch = static_cast<int>(std::count_if(first,last,[=](int j) { return j < root; }));
        const int n = static_cast<int>(block.size()), k = static_cast<int>(s.active.size());
        CI::checkedBytes(96.*n*n+80.*c.size()+24.*result.coefficients.rows()+
            CI::densityWorkspace(s,false),CIWorkspaceLimit({}));
        const auto ao = scalarOperators(hf);
        MatrixXd active(c.rows(),k);
        for (int i = 0; i < k; ++i) active.col(i) = c.col(s.active[i]);
        const MatrixXd mv = active.transpose()*ao.massVelocity*active;
        const MatrixXd d1 = active.transpose()*ao.darwin*active;
        double coreMV = 0., coreD1 = 0.;
        for (int i : s.inactive) {
            coreMV += 2.*c.col(i).dot(ao.massVelocity*c.col(i));
            coreD1 += 2.*c.col(i).dot(ao.darwin*c.col(i));
        }
        MatrixXd v(n,n), d(n,n);
        VectorXd e(n);
        const CI::Space space(s,&hf.terminate);
        for (int i = 0; i < n; ++i) {
            e[i] = energy[block[i]];
            const auto x = result.coefficients.col(block[i]);
            if (!((CI::spinAction(space,x)-result.spinSquared[block[i]]*x).norm() <= 1.e-7))
                throw std::invalid_argument("Invalid spin of scalar CI parent");
            for (int j = 0; j <= i; ++j) {
                CI::check(&hf.terminate);
                const auto dm = CI::densities(space,result.coefficients.col(block[i]),
                    result.coefficients.col(block[j]),false);
                v(i,j) = v(j,i) = traceProduct(mv,dm.one);
                d(i,j) = d(j,i) = traceProduct(d1,dm.one);
            }
        }
        // Inactive pairs add a common shift. Keep it outside the eigensolver
        // so a tight core cannot erase valence-scale splittings.
        if (n == 1) return checked({e[0],coreMV+v(0,0),coreD1+d(0,0)});
        MatrixXd h = v+d;
        e.array() -= energy[block.front()];
        h.diagonal() += e;
        if (!h.allFinite()) throw std::runtime_error("Non-finite scalar interaction matrix");
        Eigen::SelfAdjointEigenSolver<MatrixXd> solver(h);
        if (solver.info() != Eigen::Success || !solver.eigenvalues().allFinite() ||
            !solver.eigenvectors().allFinite())
            throw std::runtime_error("Degenerate scalar state interaction failed");
        const auto x = solver.eigenvectors().col(branch);
        return checked({energy[block.front()]+x.cwiseAbs2().dot(e),coreMV+x.dot(v*x),coreD1+x.dot(d*x)});
    }
}
