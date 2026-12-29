#include "HFDerivatives.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "UnrestrictedHartreeFock.h"
#include <iostream>
#include <filesystem>
#include <type_traits>

namespace {
    using namespace HartreeFock;

    void checkSingletResponse(const RestrictedHartreeFock& hf) {
        RestrictedConfigurationIInteractionSingles cis(&hf);
        if (!cis.Init()) throw std::runtime_error("CIS initialization for CPHF check");
        const Eigen::MatrixXd expected=cis.getSpinAdaptedCISSinglet()+cis.getSpinAdaptedSingletB();
        const auto matrix=RHFResponseMatrix(hf);
        const double error=(matrix-expected).cwiseAbs().maxCoeff();
        std::cout << "RHF CPHF vs singlet A+B maximum error " << error << '\n';
        if (!(error<1.e-8)) throw std::runtime_error("RHF CPHF matrix vs singlet A+B");
    }

    // At displaced geometries hold the center's densities and energy weights
    // fixed. Differentiate each term independently, using ordered AO indices.
    struct FixedDensity {
        Eigen::MatrixXd alpha,beta,p,w;
        FixedDensity(const RestrictedHartreeFock& hf)
            : alpha(.5*hf.DensityMatrix),beta(alpha),p(hf.DensityMatrix) {
            const auto o=hf.C.leftCols(hf.nrOccupiedLevels);
            w=2.*o*hf.eigenvals.head(o.cols()).asDiagonal()*o.transpose();
        }
        FixedDensity(const UnrestrictedHartreeFock& hf)
            : alpha(hf.DensityMatrixPlus),beta(hf.DensityMatrixMinus),p(alpha+beta) {
            const auto a=hf.Cplus.leftCols(hf.nrOccupiedLevelsPlus);
            const auto b=hf.Cminus.leftCols(hf.nrOccupiedLevelsMinus);
            w=a*hf.eigenvalsplus.head(a.cols()).asDiagonal()*a.transpose()
             +b*hf.eigenvalsminus.head(b.cols()).asDiagonal()*b.transpose();
        }
        Eigen::Vector4d terms(const HartreeFockAlgorithm& hf) const {
            const int n=hf.numberOfOrbitals;
            double eri=0.;
            for(int i=0;i<n;++i) for(int j=0;j<n;++j)
                for(int k=0;k<n;++k) for(int l=0;l<n;++l) {
                    const auto& ao=hf.integralsRepository;
                    eri+=p(i,j)*p(k,l)*ao.getElectronElectron(i,j,k,l)
                        -(alpha(i,j)*alpha(k,l)+beta(i,j)*beta(k,l))*ao.getElectronElectron(i,k,j,l);
                }
            return {p.cwiseProduct(hf.h).sum(),.5*eri,-w.cwiseProduct(hf.GetOverlapMatrix().matrix).sum(),
                    hf.integralsRepository.getMolecule()->NuclearRepulsionEnergy()};
        }
    };

    void invalidReferences(Systems::Molecule mol) {
        RestrictedHartreeFock hf;
        hf.normalIterAfterDIIS=0;
        hf.Init(&mol);
        hf.Calculate();
        if(!hf.converged) throw std::runtime_error("H2 derivative validation reference failed");
        auto reject=[&] {
            try { AnalyticalHF(hf,true,true); }
            catch (const std::invalid_argument&) { return; }
            catch (const std::runtime_error&) { return; }
            throw std::runtime_error("Response accepted inconsistent HF data");
        };
        const auto energy=hf.eigenvals;
        hf.eigenvals[1]+=.3;
        reject();
        hf.eigenvals=energy;
        const auto c=hf.C;
        hf.C.col(1)*=.5;
        reject();
        hf.C=c;
        const auto density=hf.DensityMatrix;
        hf.DensityMatrix.resize(1,1);
        reject();
        hf.DensityMatrix=density;
        const auto saved=mol;
        for(auto& atom:mol.atoms) atom.SetPosition(atom.position+Vector3D<double>(.1,-.2,.3));
        reject();
        mol=saved;
        mol.atoms.back().SetPosition({0.,0.,1.41});
        reject();
        mol=saved;
        hf.integralsRepository.Reset(&mol);
        try { AnalyticalHF(hf); }
        catch(const std::logic_error&) { return; }
        throw std::runtime_error("Derivatives accepted an empty AO integral table");
    }

    // Independent PySCF 2.15.1 Cartesian fixtures in atomic units.
    // Regenerate with tests/derivative_reference.py using the bundled basis.
    void checkWaterReference(const HFDerivatives& result, bool ion) {
        const double gradients[2][9] = {
            {-.002977824435,-.027131335117,.024592324628,.000747035223,-.004213995925,
             -.003532764144,.002230789212,.031345331042,-.021059560483},
            {-.004461402109,-.083014050306,.046980425442,-.004079566276,.052657467330,
             .012199932000,.008540968385,.030356582976,-.059180357442}
        };
        const double upper[2][45] = {
            {-.013479110031, .037228303812,-.049597913448, .000616864341, .011227402730,
             -.005216178794, .012862245690,-.048455706542, .054814092241, .461776699369,
             -.341604384954,-.009068228005,-.038034763562, .064270395263,-.028160075807,
             -.423741935807, .277333989691, .363043975682,-.000360443546,-.059099590905,
              .016531252807, .049958356994, .400703975859,-.379575228489, .013820531771,
             -.059733908377,-.051560406380,-.014437396112, .068802136383, .051920849926,
              .462439824771, .253177218707, .048506505647,-.424405061210,-.194077627802,
              .255832059218, .056776585173,-.317447613970,-.272363312025, .001575150421,
             -.020346429840,-.106734942167, .848146997016,-.083256361889, .651938540513},
            {-.042396267826, .043259469483,-.049929479325, .012122851671, .008140900933,
             -.002828045991, .030273416155,-.051400370406, .052757525322, .471555244979,
             -.387479929693,-.004895563342,-.042984372611, .042908173594,-.038363906141,
             -.428570872368, .344571756099, .347300862153, .000290931682,-.036335898167,
              .018902930305, .049638547643, .423815827860,-.366203792458,-.013066817919,
             -.067497972248,-.053254915506, .000943966245, .072393535633, .052963983838,
              .476843525995, .290353525141, .059357071306,-.433859153383,-.254017626973,
              .229766240766, .056082961497,-.333261698735,-.248669171070,-.031217382408,
             -.020993165166,-.105721509140, .862430025757,-.090554129126, .614872963527}
        };
        const Eigen::Map<const Eigen::VectorXd> g(gradients[ion],9);
        Eigen::MatrixXd h(9,9);
        int k=0;
        for(int i=0;i<9;++i) for(int j=i;j<9;++j) h(i,j)=h(j,i)=upper[ion][k++];
        const double ge=(g-result.gradient).cwiseAbs().maxCoeff();
        const double he=(h-result.hessian).cwiseAbs().maxCoeff();
        std::cout << "Water PySCF gradient and Hessian maximum errors " << ge << " " << he << '\n';
        if (!(ge<1.e-7 && he<1.e-6)) throw std::runtime_error("Water derivatives vs PySCF");
    }

    template<class HF>
    void derivativeTest(Systems::Molecule mol,bool cholesky,bool response) {
        HF hf;
        hf.normalIterAfterDIIS=0;
        hf.useOrthonormalBasis=cholesky;
        auto point=[&](Systems::Molecule& m) {
            hf.Init(&m);
            double E=hf.Calculate();
            if (!hf.converged) throw std::runtime_error("Derivative test SCF failed");
            return E;
        };
        point(mol);
        auto result=AnalyticalHF(hf,response,response);
        int d=int(result.gradient.size());
        if constexpr(std::is_same_v<HF,RestrictedHartreeFock>) checkSingletResponse(hf);
        const FixedDensity fixed(hf);
        const auto& parts=result.gradientParts;
        if (parts.core.size()!=d || parts.eri.size()!=d || parts.pulay.size()!=d || parts.nuclear.size()!=d ||
            !((result.gradient-parts.core-parts.eri-parts.pulay-parts.nuclear).norm()<1.e-12))
            throw std::runtime_error("Incorrect HF gradient decomposition");
        if (d==9 && response) checkWaterReference(result,mol.ElectronsNumber()==9);
        if (d==6 && mol.ElectronsNumber()==2) {
            Eigen::VectorXd g(6);
            g << 0.,0.,-.028454058434,0.,0.,.028454058434;
            if (!((result.gradient-g).norm()<1.e-8)) throw std::runtime_error("H2 gradient vs PySCF");
            if (response) {
                const Eigen::Matrix3d block=Eigen::Vector3d(.020324327453,.020324327453,.481995088708).asDiagonal();
                Eigen::MatrixXd h(6,6);
                h << block,-block,-block,block;
                if (!((result.hessian-h).norm()<1.e-8)) throw std::runtime_error("H2 Hessian vs PySCF");
            }
        }
        double gerr=0.,herr=0.,derr=0.;
        for(int i=0;i<d;++i) {
            const double h=1.e-4;
            Eigen::VectorXd g[2];
            Eigen::Vector3d mu[2];
            Eigen::Vector4d terms[2];
            double E[2];
            for(int t=0;t<2;++t) {
                auto m=mol;
                const double delta=t ? h : -h;
                auto& a=m.atoms[i/3];
                a.SetPosition(a.position+Vector3D<double>(i%3==0?delta:0,i%3==1?delta:0,i%3==2?delta:0));
                E[t]=point(m);
                terms[t]=fixed.terms(hf);
                if (response) {
                    g[t]=AnalyticalHF(hf).gradient;
                    auto v=hf.GetMoment();
                    mu[t]<<v.X,v.Y,v.Z;
                }
            }
            const Eigen::Vector4d analytical(parts.core[i],parts.eri[i],parts.pulay[i],parts.nuclear[i]);
            if (!((analytical-(terms[1]-terms[0])/(2*h)).cwiseAbs().maxCoeff()<1.e-6))
                throw std::runtime_error("HF gradient contributions vs fixed-density differences");
            gerr=(std::max)(gerr,std::abs((E[1]-E[0])/(2*h)-result.gradient[i]));
            if (response) {
                herr=(std::max)(herr,((g[1]-g[0])/(2*h)-result.hessian.col(i)).norm());
                derr=(std::max)(derr,((mu[1]-mu[0])/(2*h)-result.dipoleJacobian.col(i)).norm());
            }
        }
        std::cout << "HF derivative errors " << gerr << " " << herr << " " << derr << std::endl;
        if (!(gerr<1.e-6 && herr<1.e-5 && derr<1.e-5)) throw std::runtime_error("HF derivative mismatch");
    }
}
void runResponseTests(const std::filesystem::path& sto) {
    Chemistry::Basis basis;
    basis.Load(sto.string());
    Systems::Molecule mol;
    mol.atoms={*basis.FindAtomByZ(1),*basis.FindAtomByZ(1)};
    mol.atoms[1].SetPosition({0,0,1.4});
    mol.alphaElectrons=mol.betaElectrons=1;
    mol.Init();
    invalidReferences(mol);
    derivativeTest<RestrictedHartreeFock>(mol,false,true);
    mol.betaElectrons=0;
    derivativeTest<UnrestrictedHartreeFock>(mol,true,true);
    // Break the symmetry and exercise Cartesian polarization through the
    // full response equations and all six finite-difference directions.
    auto polarized=mol;
    polarized.atoms[0].AddShell("D");
    auto& shell=polarized.atoms[0].shells.back();
    shell.AddGaussians(.65);
    shell.Normalize();
    polarized.atoms[1].SetPosition({.35,-.65,1.3});
    polarized.Init();
    derivativeTest<UnrestrictedHartreeFock>(polarized,false,true);
    mol.atoms.push_back(*basis.FindAtomByZ(8));
    mol.atoms[0].SetPosition({.15,1.33,-1.23});
    mol.atoms[1].SetPosition({.24,-1.5,-1.1});
    mol.alphaElectrons=mol.betaElectrons=5;
    mol.Init();
    derivativeTest<RestrictedHartreeFock>(mol,true,true);
    mol.betaElectrons=4;
    derivativeTest<UnrestrictedHartreeFock>(mol,false,true);
}
