#include "GaussianDerivatives.h"
#include "RestrictedHartreeFock.h"
#include <filesystem>
#include <iostream>
#include <limits>

void runGaussianTests(const std::filesystem::path& sto)
{
    using namespace HartreeFock;
    int step=0;
    auto check=[&](double a,double b,double tol=1.e-7) {
        ++step;
        if (!(std::abs(a-b)<tol)) {
            std::cerr << "Gaussian check " << step << " derivative " << a << " reference " << b << '\n';
            throw std::runtime_error("Gaussian derivative mismatch");
        }
    };
    GaussianIntegrals::IntegralsRepository cache;
    cache.getBoysFunctions(0,.1);
    check(cache.getBoysFunctions(9,.1).functions.at(9),0.048080550314777884,1.e-11);
    // Independent high-precision integrals of t^(2m) exp(-T t^2), 0..1.
    // The highest shifted powers can overflow T^(2m+1) even when F_m is normal.
    for (auto [order,T,expected] : {std::tuple<int,double,double>{32,1.e8,2.3167030394256952e-226},
         {33,33.,4.957922682466789e-16}, {19,160.,1.450411692769092e-27},
         {170,500.,1.8613260926605222e-155}, {190,192.,2.0836138822780394e-85},
         {12,1.e-14,.03999999999999963}, {11,12.,1.3781528936897324e-6},
         {0,3.5,.4698470352016235}, {32,0.,1./65.}}) {
        const auto& f=cache.getBoysFunctions(order,T).functions;
        check(f.at(order)/expected,1.,2.e-14);
        check(GaussianIntegrals::BoysFunction{}(order,T)/expected,1.,2.e-14);
        if (T>0.) check(f.front(),.5*std::sqrt(M_PI/T)*std::erf(std::sqrt(T)),2.e-14);
    }
    // At very large separations the top order can underflow even though
    // many of the requested lower orders are still representable.
    check(cache.getBoysFunctions(900,800.).functions.at(0),.5*std::sqrt(M_PI/800.),1.e-15);
    check(GaussianIntegrals::BoysFunction{}(201.5,271.)/2.749512787543978e-115,1.,2.e-14);
    Chemistry::Basis basis;
    basis.Load(sto.string());
    Systems::Molecule mol;
    mol.atoms={*basis.FindAtomByZ(8),*basis.FindAtomByZ(1),*basis.FindAtomByZ(1)};
    mol.atoms[0].AddShell("D");
    auto& shell=mol.atoms[0].shells.back();
    shell.AddGaussians(.65);
    shell.Normalize();
    mol.atoms[1].SetPosition({.1,1.3,-1.2});
    mol.atoms[2].SetPosition({.4,-1.5,-1.1});
    mol.alphaElectrons=mol.betaElectrons=5;
    mol.Init();
    auto invalidPrimitive=[&](auto corrupt) {
        auto bad=mol;
        corrupt(bad.atoms[0].shells[0].basisFunctions[0].gaussianOrbitals[0]);
        try { Deriv::BasisDerivatives ignore(bad); }
        catch(const std::invalid_argument&) { return; }
        throw std::runtime_error("Derivative workspace accepted a corrupt primitive");
    };
    invalidPrimitive([](auto& g){ g.centerID=3; });
    invalidPrimitive([](auto& g){ g.center.X+=.1; });
    invalidPrimitive([](auto& g){ ++g.angularMomentum.m; });
    invalidPrimitive([](auto& g){ g.alpha=0.; });
    invalidPrimitive([](auto& g){ g.alpha=std::numeric_limits<double>::infinity(); });
    Deriv::BasisDerivatives kernels(mol);
    RestrictedHartreeFock hf;
    hf.Init(&mol);
    const int n=hf.numberOfOrbitals;
    for(int i=0;i<n;++i) for(int j=0;j<=i;++j) {
        auto pair=kernels.pair(i,j,true);
        check(pair.core.value,hf.h(i,j));
        check(pair.overlap.value,hf.GetOverlapMatrix().matrix(i,j));
        check((pair.position.leftCols(3)+pair.position.middleCols(3,3)+pair.position.rightCols(3)
            -pair.overlap.value*Eigen::Matrix3d::Identity()).norm(),0.);
        int k=(i+1)%n,l=n-1;
        auto v=kernels.eri(i,j,k,l,true);
        check(v.value,hf.integralsRepository.getElectronElectron(i,j,k,l));
        check((v.first-kernels.eri(l,k,i,j,false).first).norm(),0.);
    }
    const auto eri=kernels.eri(6,n-2,3,n-1,true);
    const auto single=kernels.eri(0,0,0,0,true);
    if (!single.first.isZero(0.) || !single.second.isZero(0.))
        throw std::runtime_error("One-center repulsion derivatives must vanish exactly");
    const auto repeated=kernels.eri(n-1,0,0,0,true);
    const auto pair=kernels.pair(4,n-1,true);
    const auto nn=kernels.repulsion(true);
    const double h=2.e-5;
    for(int i=0;i<9;++i) {
        auto move=[&](double delta) {
            auto m=mol;
            auto& atom=m.atoms[i/3];
            atom.SetPosition(atom.position+Vector3D<double>(i%3==0?delta:0,i%3==1?delta:0,i%3==2?delta:0));
            return m;
        };
        auto plus=move(h),minus=move(-h);
        Deriv::BasisDerivatives p(plus),m(minus);
        auto test=[&](const Deriv::Integral& target,const Deriv::Integral& a,const Deriv::Integral& b) {
            check(target.first[i],(a.value-b.value)/(2*h));
            check((target.second.col(i)-(a.first-b.first)/(2*h)).norm(),0.);
        };
        test(nn,p.repulsion(false),m.repulsion(false));
        test(eri,p.eri(6,n-2,3,n-1,false),m.eri(6,n-2,3,n-1,false));
        test(repeated,p.eri(n-1,0,0,0,false),m.eri(n-1,0,0,0,false));
        test(pair.core,p.pair(4,n-1,false).core,m.pair(4,n-1,false).core);
        test(pair.overlap,p.pair(4,n-1,false).overlap,m.pair(4,n-1,false).overlap);
        const double a=kernels.coulomb(5,n-1,1,i%3),b=kernels.coulomb(5,n-1,1,-1,i%3);
        check(i/3==0?a:(i/3==2?b:-a-b),(p.coulomb(5,n-1,1)-m.coulomb(5,n-1,1))/(2*h));
    }
    // Four different centers exercise the general shifted quartet and all
    // nine independent relative directions. Check mixed second derivatives.
    auto four=mol;
    four.atoms.push_back(*basis.FindAtomByZ(1));
    four.atoms.back().SetPosition({-1.,.75,.4});
    four.Init();
    const auto general=Deriv::BasisDerivatives(four).eri(5,n-2,n-1,n,true);
    for (int i=0;i<12;++i) {
        auto first=[&](double delta)->Eigen::VectorXd {
            auto m=four;
            auto& a=m.atoms[i/3];
            a.SetPosition(a.position+Vector3D<double>(i%3==0?delta:0,i%3==1?delta:0,i%3==2?delta:0));
            return Deriv::BasisDerivatives(m).eri(n,n-1,n-2,5,false).first;
        };
        check((general.second.col(i)-(first(h)-first(-h))/(2*h)).norm(),0.);
    }
    std::cout << "Center derivatives through second order passed\n";
}
