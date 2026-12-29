#include "MRPT2Contract.h"
#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

namespace HartreeFock::PT {
    // At most two indices. Order matters for the two E generators, including
    // products with one internal E. Distinct spectators occur in both orders.
    static double choices(const Occ& outside,int degree,int k) {
        if (outside.empty()) return degree==1 ? k : double(k)*k;
        if (outside.size()==1) return degree==1 ? 1. : 2.*k;
        return degree==1 ? 0. : outside[0]==outside[1] ? 1. : 2.;
    }
    static double columns(const Pattern& key,int k) {
        double n=0.;
        for (int d : {1,2}) n+=choices(key.holes,d,k)*choices(key.particles,d,k);
        return n;
    }

    // Only the equality pattern of each pair matters for dimensions. Bound
    // the retained rank by min(rows,columns) before allocating any generators.
    double contractionBytes(const ActiveSpace& s,const MRPT2Options& o,PTBackend backend) {
        Integrals a;
        a.k=int(s.active.size());
        a.inactive=int(s.inactive.size());
        a.m=a.k+a.inactive+int(s.external.size());
        a.frozen=int(o.frozenInactive.size());
        auto groups=[](int start,int count,auto emit) {
            emit(Occ{},1.);
            if (count) {
                emit(Occ{start},double(count));
                emit(Occ{start,start},double(count));
                if (count>1) emit(Occ{start,start+1},count*(count-1.)/2.);
            }
        };
        double retained=0.,rank=0.,scratch=0.;
        const bool coupled=o.method==MRPT2Method::SingleStateCASPT2;
        groups(a.frozen,a.inactive-a.frozen,[&](const Occ& h,double nh){
            groups(a.inactive+a.k,int(s.external.size()),[&](const Occ& p,double np){
                const Pattern key{h,p};
                if (key.type()<0) return;
                double n=0.;
                for (const auto& sector : sectors(key,a,s)) n+=sector.size;
                if (!n) return;
                const double cols=columns(key,a.k),r=(std::min)(cols,n);
                const double rows=n*(320.+24.*a.m);
                const double work=rows+8.*(8.*n*cols+12.*r*r+16.*(n+cols))+4096.;
                scratch=(std::max)(scratch,work);
                if (coupled) {
                    rank+=nh*np*r;
                    retained+=nh*np*(rows+8.*n*(r+4.)+512.);
                }
            });
        });
        if (coupled) {
            const auto upper=CI::checkedBytes(rank,(std::numeric_limits<std::size_t>::max)());
            retained+=solverBytes(Index(upper),backend);
        }
        return retained+scratch;
    }

    template<class Emit> static void ordered(const Occ& fixed,int degree,const Integrals& a,Emit emit) {
        const int lo=a.inactive,hi=lo+a.k;
        if (degree==1) {
            if (fixed.empty()) for (int i=lo;i<hi;++i) emit(i,-1);
            if (fixed.size()==1) emit(fixed[0],-1);
        } else if (fixed.size()==2) {
            emit(fixed[0],fixed[1]);
            if (fixed[0]!=fixed[1]) emit(fixed[1],fixed[0]);
        } else for (int i=lo;i<hi;++i) {
            if (fixed.empty()) for (int j=lo;j<hi;++j) emit(i,j);
            else { emit(i,fixed[0]); emit(fixed[0],i); }
        }
    }

    template<class Emit> static void excite(const Occ& ket,int p,int q,int m,Emit emit) {
        for (int spin : {0,m}) {
            Occ bra=ket;
            const int sign=CI::act(bra,q+spin,false);
            if (!sign) continue;
            const int phase=CI::act(bra,p+spin,true);
            if (phase) emit(bra,sign*phase);
        }
    }

    static MatrixXd generators(const Problem& job,const Pattern& key,const std::vector<Occ>& rows) {
        const auto& a=job.a;
        std::map<Occ,Index> lookup;
        for (Index d=0;d<Index(rows.size());++d) lookup.emplace(rows[d],d);
        MatrixXd B=MatrixXd::Zero(rows.size(),Index(columns(key,a.k)));
        Index col=0;
        for (int degree : {1,2}) ordered(key.holes,degree,a,[&](int q,int s){
            ordered(key.particles,degree,a,[&](int p,int r){
                CI::check(job.parent.stop);
                for (Index d=0;d<job.parent.dim;++d) {
                    if (d%1024==0) CI::check(job.parent.stop);
                    if (job.root[d]==0.) continue;
                    const Occ ket=embed(a,job.parent.determinant(d));
                    excite(ket,p,q,a.m,[&](const Occ& y,int sign) {
                        if (degree==1) B(lookup.at(y),col)+=sign*job.root[d];
                        else excite(y,r,s,a.m,[&](const Occ& z,int phase) {
                            B(lookup.at(z),col)+=phase*sign*job.root[d];
                        });
                    });
                }
                ++col;
            });
        });
        if (col!=B.cols()) throw std::logic_error("PT2 generator count mismatch");
        return B;
    }

    MatrixXd orthogonalize(MatrixXd& B,const MRPT2Options& o,double& cutoff) {
        if (!B.size()) return MatrixXd(B.rows(),0);
        for (Index j=0;j<B.cols();++j) {
            const double n=B.col(j).norm();
            // Screen in the physical metric before scaling. Otherwise a
            // symmetry-forbidden column left at roundoff by the CI solve
            // becomes a unit vector (notably H6 after orbital optimization).
            if (n*n>o.metricAbsolute) B.col(j)/=n;
            else B.col(j).setZero();
        }
        // sigma^2 are the eigenvalues of the scaled overlap. Working with
        // B directly avoids losing precision in nearly dependent columns.
        // Divide and conquer on large blocks, Jacobi on small ones.
        const Eigen::BDCSVD<MatrixXd,Eigen::ComputeThinU> svd(B);
        if (svd.info()!=Eigen::Success) throw std::runtime_error("PT2 contraction SVD failed");
        const auto& sigma=svd.singularValues();
        cutoff=(std::max)(o.metricAbsolute,o.metricRelative*sigma[0]*sigma[0]);
        const Index rank=(sigma.array().square()>cutoff).count();
        return svd.matrixU().leftCols(rank);
    }

    Block contract(const Problem& job,const Pattern& key,const std::vector<Sector>& spins) {
        auto& out=job.out;
        auto& cls=out.classes[key.type()];
        ++cls.patterns;
        const auto start=Clock::now();
        Block block;
        block.type=key.type();
        const Index n=spins.empty() ? 0 : spins.back().start+spins.back().size;
        out.candidateRows+=n;
        const auto raw=std::size_t(columns(key,job.a.k));
        cls.rawColumns+=raw;
        out.rawColumns+=raw;
        if (!n) return block;
        VectorXd source(n);
        block.rows.reserve(n);
        for (const auto& spin : spins) {
            const CI::Space space(CI::allActive(job.a.k,spin.na,spin.nb),job.parent.stop);
            source.segment(spin.start,spin.size)=job.source(spin,space);
            for (Index d=0;d<spin.size;++d)
                block.rows.push_back(embed(job.a,space.determinant(d),spin));
        }
        const double norm=source.squaredNorm();
        cls.sourceNormSquared+=norm;
        out.sourceNormSquared+=norm;
        // A zero right-hand side can couple to another pattern through F.
        // Never skip these columns in CASPT2.
        auto B=generators(job,key,block.rows);
        double cutoff=0.;
        block.U=orthogonalize(B,job.options,cutoff);
        CI::check(job.parent.stop);
        out.metricCutoff=(std::max)(out.metricCutoff,cutoff);
        const auto rank=block.U.cols();
        block.b=block.U.transpose()*source;
        const double err=(source-block.U*block.b).squaredNorm();
        cls.discardedNormSquared+=err;
        out.projectionError=std::hypot(out.projectionError,std::sqrt(err));
        // The metric cuts squared singular values. Compare a norm with the
        // corresponding amplitude, retaining a ceiling for overly loose
        // cutoffs and a numerical floor when the requested cutoff is zero.
        const double tolerance=std::clamp(std::sqrt(out.metricCutoff),1.e-8,1.e-5);
        if (!(out.projectionError<=tolerance*(std::max)(1.,std::sqrt(out.sourceNormSquared))))
            throw std::runtime_error("PT2 contraction discarded a significant part of the source.");
        if (rank) ++cls.retainedPatterns;
        block.first=Index(out.retainedRank);
        cls.retainedRank+=rank;
        out.retainedRank+=rank;
        out.sourceSeconds+=seconds(start);
        return block;
    }

    void partiallyContracted(const Problem& job) {
        auto& out=job.out;
        patterns(job.a,[&](const Pattern& key) {
            CI::check(job.parent.stop);
            const auto spins=sectors(key,job.a,job.s);
            const auto block=contract(job,key,spins);
            const auto& U=block.U;
            if (!U.cols()) return;
            const auto start=Clock::now();
            const auto offset=key.offset(job.a)-out.parentHartree;
            MatrixXd W(U.rows(),U.cols());
            for (const auto& spin : spins) {
                CI::Space space(CI::allActive(job.a.k,spin.na,spin.nb),job.parent.stop);
                CI::Direct h(job.a.active,space);
                for (Index j=0;j<U.cols();++j) {
                    const auto x=U.col(j).segment(spin.start,spin.size);
                    W.col(j).segment(spin.start,spin.size)=h.apply(x)+offset*x;
                }
            }
            const MatrixXd A=U.transpose()*W;
            MRPT2State local;
            local.backend=PTBackend::Reference;
            solve([&](const VectorXd& x)->VectorXd{return A*x;},block.b,job.options,local,job.parent.stop);
            auto& cls=out.classes[block.type];
            const double gap=*local.closestDenominator;
            if (!cls.closestDenominator || std::abs(gap)<std::abs(*cls.closestDenominator))
                cls.closestDenominator=gap;
            if (!out.closestDenominator || std::abs(gap)<std::abs(*out.closestDenominator)) {
                out.closestDenominator=gap;
                out.closestCoupling=local.closestCoupling;
            }
            cls.correctionHartree+=local.correctionHartree;
            out.correctionHartree+=local.correctionHartree;
            out.firstOrderNormSquared+=local.firstOrderNormSquared;
            out.residual=std::hypot(out.residual,local.residual);
            out.intruder=out.intruder || local.intruder;
            out.largestAmplitude=(std::max)(out.largestAmplitude,local.largestAmplitude);
            out.solveSeconds+=seconds(start);
        });
    }
}
