#include "InfraredMeasurement.h"

#include "HartreeFockEigenABI.h"
#include <unsupported/Eigen/FFT>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace HartreeFock {
namespace {
    using namespace std::numbers;
    using Stop=const std::atomic_bool*;
    void check(Stop cancel) {
        if(cancel && *cancel) throw std::runtime_error("IR measurement cancelled.");
    }
    constexpr double sigmaPerFwhm = 0.42466090014400953;
    constexpr double boltzmann = 1.380649e-23, massUnit = 1.66053906892e-27, light = 299792458.;
    using Complex=std::complex<double>;
    struct Profile { double center, strength, sigma, gamma, dispersion; };

    // Weideman's rational expansion of the Faddeeva function in the upper
    // half-plane (https://doi.org/10.1137/0731077). Compute the real Fourier
    // coefficients once by direct cosine summation on the symmetric grid.
    double voigt(double offset, double sigma, double gamma,double strength,double dispersion)
    {
        const double x=offset/sigma;
        if (!gamma) return strength*inv_sqrtpi/(sqrt2*sigma)*std::exp(-.5*x*x);
        const double d=offset*offset+gamma*gamma;
        if (d>512.*sigma*sigma) {
            if(dispersion) {
                const Complex u=Complex(offset,-gamma)/d,z=sigma*sigma*u*u;
                Complex series=1.,term=1.;
                for(int k=1;k<=9;++k) {
                    term*=double(2*k-1)*z;
                    series+=term;
                    if(std::norm(term)<1.e-32) break;
                }
                return -(Complex(strength,dispersion)*series*u).imag()/pi;
            }
            // Far from the pole, average the Lorentzian's Taylor series over
            // the Gaussian. Odd moments vanish. Retain the pressure wings.
            const double a=2.*offset*sigma/d, b=-sigma*sigma/d;
            double even=1., odd=a, sum=1., moment=1.;
            for (int k=2; k<=18; k+=2) {
                even=a*odd+b*even;
                odd=a*even+b*odd;
                moment*=k-1.;
                sum+=moment*even;
                // |coefficient of order k| <= (k+1) * (sigma/sqrt(d))^k
                if (b> -1.e-7 && k>=4) break;
                if (b> -1.e-4 && k>=8) break;
            }
            return strength*sum*gamma/(pi*d);
        }
        constexpr int n=32;
        static const double L=std::sqrt(n/sqrt2);
        static const auto coefficients=[] {
            std::array<double,n> c{};
            for (int j=0; j<2*n; ++j) {
                const double theta=j*pi/(2*n), t=L*std::tan(theta/2);
                const double sample=(j ? 2. : 1.)*std::exp(-t*t)*(L*L+t*t)/(4*n);
                for (int k=0; k<n; ++k) c[k]+=sample*std::cos((k+1)*theta);
            }
            return c;
        }();
        using Complex=std::complex<double>;
        const Complex u=1./Complex(L+gamma/(sqrt2*sigma),-x/sqrt2);
        const Complex z=2.*L*u-1.;
        Complex p=0.;
        for (int k=n-1; k>=0; --k) p=p*z+coefficients[k];
        const auto w=(2.*p*u+inv_sqrtpi)*u;
        return (strength*w.real()-dispersion*w.imag())*inv_sqrtpi/(sqrt2*sigma);
    }

    // Group distant lines without a pressure-wing cutoff. Each node stores
    // strength-weighted moments including the individual Doppler variances.
    class Density {
        struct Node {
            std::size_t begin,end,left=0,right=0;
            double center=0.,radius=0.;
            std::array<Complex,16> moments{};
        };
        std::vector<Profile> lines;
        std::vector<Node> tree;
        bool pressure=false;
        double narrowest;
        Stop cancel;

        std::size_t build(std::size_t begin,std::size_t end)
        {
            check(cancel);
            const auto idx=tree.size();
            tree.push_back({begin,end});
            if (end-begin>12) {
                const auto mid=std::midpoint(begin,end);
                const auto left=build(begin,mid), right=build(mid,end);
                tree[idx].left=left;
                tree[idx].right=right;
            }
            auto& node=tree[idx];
            node.center=std::midpoint(lines[begin].center,lines[end-1].center);
            for (auto i=begin; i<end; ++i) {
                const auto& l=lines[i];
                node.radius=(std::max)(node.radius,std::abs(l.center-node.center)+l.gamma+12.*l.sigma);
            }
            if (pressure) for (auto i=begin; i<end; ++i) {
                const auto& l=lines[i];
                const Complex h=Complex(l.center-node.center,-l.gamma)/node.radius;
                const double s=l.sigma/node.radius;
                auto& m=node.moments;
                Complex prev(l.strength,l.dispersion), cur=h*prev;
                m[0]+=prev;
                m[1]+=cur;
                for (std::size_t k=2; k<m.size(); ++k) {
                    const Complex next=h*cur+(k-1)*s*s*prev;
                    m[k]+=next;
                    prev=cur;
                    cur=next;
                }
            }
            return idx;
        }

        double density(double x,std::size_t idx) const
        {
            const auto& node=tree[idx];
            const double t=x-node.center, r=node.radius;
            if (!pressure && std::abs(t)>r) return 0.;
            if (pressure && 10.*r<std::abs(t)) {
                // Im of the complex Gaussian moment expansion of the
                // resolvent. Both variable widths and dispersive residues
                // enter before grouping, so distant wings are retained.
                const auto& m=node.moments;
                const double a=r/t;
                double sum=m.back().imag();
                for(int k=int(m.size())-2;k>=0;--k) sum=m[k].imag()+a*sum;
                return -sum/(pi*t);
            }
            if (node.left) return density(x,node.left)+density(x,node.right);
            double sum=0.;
            for (auto i=node.begin; i<node.end; ++i) {
                const auto& l=lines[i];
                sum+=voigt(x-l.center,l.sigma,l.gamma,l.strength,l.dispersion);
            }
            return sum;
        }
    public:
        Density(const std::vector<InfraredLine>& input,const InfraredMeasurement& p,double instrumentSigma,Stop stop)
            : narrowest(INFINITY), cancel(stop)
        {
            auto poles=InfraredPoles(input,p,stop);
            if(p.progress) p.progress("Grouping infrared line profiles",0,0);
            lines.reserve(poles.size());
            for (const auto& l:poles) {
                check(stop);
                if (!l.absorption && !l.dispersion) continue;
                const double doppler=l.centerCm*std::sqrt(boltzmann*p.temperatureK/(l.massU*massUnit))/light;
                const double sigma=std::hypot(doppler,instrumentSigma);
                if (!(sigma>0. && std::isfinite(sigma))) throw std::invalid_argument("Invalid Gaussian line width.");
                lines.push_back({l.centerCm,l.absorption,sigma,l.hwhmCm,l.dispersion});
                pressure|=l.hwhmCm>0.;
                narrowest=(std::min)(narrowest,(std::max)(sigma,l.hwhmCm));
            }
            std::sort(lines.begin(),lines.end(),[](auto a,auto b){return a.center<b.center;});
            if (!lines.empty()) build(0,lines.size());
        }
        double operator()(double x) const { check(cancel); return tree.empty() ? 0. : density(x,0); }
        bool empty() const { return lines.empty(); }
        double minWidth() const { return narrowest; }

        // Resolve even isolated Doppler cores far narrower than a detector
        // pixel. Enlarge integration panels gradually in the gaps.
        double panelWidth(double x) const
        {
            auto it=std::lower_bound(lines.begin(),lines.end(),x,[](auto l,double v){return l.center<v;});
            double distance=it==lines.end() ? INFINITY : it->center-x;
            if (it!=lines.begin()) distance=(std::min)(distance,x-(it-1)->center);
            return (std::max)(narrowest*.5,distance*.25);
        }
    };

    constexpr double nodes[]={.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363};
    constexpr double weights[]={.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};

    // Sample disjoint, fixed blocks against the same immutable line tree.
    // A block is small enough to balance line-rich intervals against gaps.
    template<class Work>
    void sampleBlocks(const InfraredMeasurement& p,Stop stop,std::size_t n,Work work) {
        constexpr std::size_t block=512;
        RunSurfaceJobs(p.jobs,(n+block-1)/block,65536.,"Sampling infrared spectrum",p.progress,stop,
            [&](std::size_t k,Stop halt) {
                for(auto i=k*block;i<(std::min)(n,(k+1)*block);++i) {
                    if(i%32==0) check(halt);
                    work(i);
                }
            });
    }

    // Triangular FTIR apodization has a normalized sinc² response. Work on
    // absorbed flux (zero outside the padded interval), after saturation.
    // As in the CO2 comparison, FFT zero padding prevents circular wrap.
    void triangular(const Density& density,const std::vector<double>& x,double resolution,
                    double column,double step,std::vector<double>& result,Stop stop,const InfraredMeasurement& p) {
        const auto [low,high]=std::minmax_element(x.begin(),x.end());
        const double dx=step ? (std::min)(resolution/100.,step) : resolution/100.;
        const double start=*low-500.*resolution, finish=*high+500.*resolution;
        const double intervals=std::ceil((finish-start)/dx);
        if(!(dx>0. && start+dx>start && finish+dx>finish && intervals>=2. && intervals<2097152))
            throw std::length_error("FTIR mesh too large. Narrow the plot window or increase the resolution interval.");
        const std::size_t n=1+static_cast<std::size_t>(intervals);
        std::size_t size=1;
        while(size<2*n) size*=2;
        using Complex=std::complex<double>;
        std::vector<Complex> signal(size),kernel(size),work;
        auto value=[&](double q) {
            const double v=density(q);
            return column ? -std::expm1(-column*v) : v;
        };
        if(density.minWidth()>=5.*dx) {
            sampleBlocks(p,stop,n,[&](std::size_t i){ signal[i]=value(start+i*dx); });
        } else {
            // Integrate narrower cores on adaptive panels. Deposit the
            // area and first moment on the two enclosing FFT samples.
            std::vector<double> right(n-1);
            sampleBlocks(p,stop,n-1,[&](std::size_t i) {
                const double base=start+i*dx, end=start+(i+1)*dx;
                for(double lo=base;lo<end;) {
                    const double hi=(std::min)(end,lo+density.panelWidth(lo));
                    if(!(hi>lo)) throw std::invalid_argument("Unresolvable FTIR line width.");
                    const double half=.5*(hi-lo);
                    for(int k=0;k<4;++k) for(double sign:{-1.,1.}) {
                        const double q=lo+half*(1.+sign*nodes[k]);
                        const double f=(q-base)/dx, y=value(q)*weights[k]*half/dx;
                        signal[i]+=(1.-f)*y;
                        right[i]+=f*y;
                    }
                    lo=hi;
                }
            });
            for(std::size_t i=1;i<n;++i) signal[i]+=right[i-1];
        }
        if(p.progress) p.progress("Convolving FTIR response",0,0);
        kernel[0]=dx/resolution;
        for(std::size_t i=1;i<n;++i) {
            const double z=pi*i*dx/resolution,s=std::sin(z)/z;
            kernel[i]=kernel[size-i]=s*s*dx/resolution;
        }
        Eigen::FFT<double> fft;
        check(stop);
        fft.fwd(work,signal);
        check(stop);
        fft.fwd(signal,kernel);
        for(std::size_t i=0;i<size;++i) work[i]*=signal[i];
        check(stop);
        fft.inv(kernel,work);
        for(std::size_t k=0;k<x.size();++k) {
            const double q=(x[k]-start)/dx;
            const auto i=static_cast<std::size_t>(q);
            if(i<1 || i+2>=n) throw std::invalid_argument("Invalid FTIR sample position.");
            const double f=q-i;
            const double flux=(-f*(f-1)*(f-2)*kernel[i-1].real()+3*(f+1)*(f-1)*(f-2)*kernel[i].real()
                -3*(f+1)*f*(f-2)*kernel[i+1].real()+(f+1)*f*(f-1)*kernel[i+2].real())/6.;
            if(!std::isfinite(flux) || (column && flux>=1.)) throw std::overflow_error("Invalid FTIR transmission.");
            const double y=(std::max)(flux,0.);
            result[k]=column ? -std::log1p(-y)/ln10 : y;
        }
    }

    struct Pixel {
        double center;
        std::size_t index;
        double norm=0., transmission=0., absorbed=0.;
    };

    // Integrate all overlapping instrument windows in one pass. Each gas
    // opacity is evaluated once per Gauss-Legendre node and shared by pixels.
    void measure(const Density& density,const std::vector<double>& x,double sigma,double column,
        double step,std::vector<double>& result,const InfraredMeasurement& options,Stop stop)
    {
        std::vector<Pixel> pixels;
        for (std::size_t i=0; i<x.size(); ++i) pixels.push_back({x[i],i});
        std::sort(pixels.begin(),pixels.end(),[](auto a,auto b){return a.center<b.center;});
        const double radius=10.*sigma, maxStep=step ? (std::min)(sigma,step) : sigma;
        // Preserving a fixed decomposition makes even adaptive integration
        // independent of worker count. Each worker owns complete pixels.
        constexpr std::size_t chunk=512;
        RunSurfaceJobs(options.jobs,(pixels.size()+chunk-1)/chunk,65536.,"Integrating detector pixels",
            options.progress,stop,[&](std::size_t kBlock,Stop halt) {
            std::size_t first=kBlock*chunk,last=first;
            const auto end=(std::min)(first+chunk,pixels.size());
            double lo=pixels[first].center-radius;
            while (first<end) {
                check(halt);
                lo=(std::max)(lo,pixels[first].center-radius);
                const double hi=lo+(std::min)(maxStep,density.panelWidth(lo));
                if (!(hi>lo && std::isfinite(hi))) throw std::invalid_argument("Unresolvable measurement grid.");
                while (last<end && pixels[last].center-radius<=hi) ++last;
                const double half=.5*(hi-lo);
                for (int k=0; k<4; ++k) for (double sign:{-1.,1.}) {
                    const double q=lo+half*(1.+sign*nodes[k]);
                    const double tau=column*density(q);
                    const double t=std::exp(-tau), absorbed=-std::expm1(-tau);
                    for (auto i=first; i<last; ++i) {
                        auto& p=pixels[i];
                        const double z=(q-p.center)/sigma;
                        const double w=weights[k]*half*std::exp(-.5*z*z);
                        p.norm+=w;
                        p.transmission+=w*t;
                        p.absorbed+=w*absorbed;
                    }
                }
                lo=hi;
                while (first<end && pixels[first].center+radius<=lo) ++first;
            }
        });
        for (const auto& p:pixels) {
            if (!(p.transmission>0.)) throw std::overflow_error("IR transmission below numerical range.");
            result[p.index]=p.absorbed<.5*p.norm ? -std::log1p(-p.absorbed/p.norm)/ln10
                                                  : -std::log10(p.transmission/p.norm);
        }
    }
}

std::vector<double> SampleInfrared(const std::vector<InfraredLine>& lines,
    const std::vector<double>& x,const InfraredMeasurement& p,Stop cancel)
{
    check(cancel);
    for (double v:{p.temperatureK,p.pressureAtm,p.lorentzHwhmCmPerAtm,p.columnMolPerCm2,
                   p.instrumentFwhmCm,p.gridStepCm,p.triangularResolutionCm,
                   p.pressureAtm*p.lorentzHwhmCmPerAtm,1.e5*p.columnMolPerCm2})
        if (!(v>=0. && std::isfinite(v))) throw std::invalid_argument("Invalid infrared measurement parameters.");
    if (!p.temperatureK) throw std::invalid_argument("Positive Doppler temperature required.");
    if(p.instrumentFwhmCm && p.triangularResolutionCm)
        throw std::invalid_argument("Select a single IR instrument response.");
    for (double v:x) if (!(v>=0. && std::isfinite(v))) throw std::invalid_argument("Invalid IR sample position.");
    const double sigma=p.instrumentFwhmCm*sigmaPerFwhm;
    const double column=1.e5*p.columnMolPerCm2; // cm per km
    // In the thin limit the instrument and Doppler Gaussian variances add.
    if(p.progress) p.progress("Building infrared line profiles",0,0);
    const Density density(lines,p,column ? 0. : sigma,cancel);
    std::vector<double> result(x.size());
    if (x.empty() || density.empty()) return result;
    if (p.triangularResolutionCm) triangular(density,x,p.triangularResolutionCm,column,p.gridStepCm,result,cancel,p);
    else if (column && sigma) measure(density,x,sigma,column,p.gridStepCm,result,p,cancel);
    else sampleBlocks(p,cancel,x.size(),[&](std::size_t i){ result[i]=density(x[i])*(column ? column/ln10 : 1.); });
    for (double v:result)
        if (!(v>=0. && std::isfinite(v))) throw std::overflow_error("Invalid infrared measurement result.");
    return result;
}
}
