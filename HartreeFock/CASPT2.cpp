#include "MRPT2Contract.h"
#include <map>

namespace HartreeFock::PT {
    namespace {
        // U is block diagonal, but F is not. Lift all patterns together
        // before applying a single global one-body operator.
        struct Coupled {
            const Problem& job;
            std::vector<Block> blocks;
            Index rows=0;
            VectorXd rhs;

            explicit Coupled(const Problem& problem) : job(problem) {
                patterns(job.a,[&](const Pattern& key) {
                    CI::check(job.parent.stop);
                    auto block=contract(job,key,sectors(key,job.a,job.s));
                    if (!block.U.cols()) return;
                    block.offset=rows;
                    rows+=block.U.rows();
                    blocks.push_back(std::move(block));
                });
                rhs.resize(job.out.retainedRank);
                for (const auto& b : blocks)
                    rhs.segment(b.first,b.U.cols())=b.b;
            }

            VectorXd lift(const VectorXd& x) const {
                VectorXd u(rows);
                for (const auto& b : blocks)
                    u.segment(b.offset,b.U.rows()).noalias()=b.U*x.segment(b.first,b.U.cols());
                return u;
            }

            VectorXd project(const VectorXd& y) const {
                VectorXd result(rhs.size());
                for (const auto& b : blocks)
                    result.segment(b.first,b.U.cols()).noalias()=
                        b.U.transpose()*y.segment(b.offset,b.U.rows());
                return result;
            }

            void compute(const Action& fock) const {
                const VectorXd t=solve([&](const VectorXd& x) {
                    return project(fock(lift(x)));
                },rhs,job.options,job.out,job.parent.stop);
                for (const auto& b : blocks)
                    job.out.classes[b.type].correctionHartree+=b.b.dot(t.segment(b.first,b.U.cols()));
            }

            // Reference action via CI spin-string links in the complete
            // N-alpha/N-beta sector. No assumption on external occupations.
            void referenceAction() const {
                const auto& a=job.a;
                const CI::Space all(CI::allActive(a.m,a.inactive+job.s.nAlpha,
                    a.inactive+job.s.nBeta),job.parent.stop);
                std::vector<Index> full;
                full.reserve(rows);
                for (const auto& b : blocks) for (const auto& d : b.rows)
                    full.push_back(rank(d,a.m,all.rows));
                compute([&](const VectorXd& x) -> VectorXd {
                    VectorXd y=VectorXd::Zero(all.dim);
                    for (Index i=0;i<rows;++i) {
                        if (i%512==0) CI::check(all.stop);
                        if (!x[i]) continue;
                        all.eachLink(full[i],[&](int p,int q,Index j,int sign) {
                            y[j]+=sign*a.f(p,q)*x[i];
                        });
                    }
                    VectorXd result=-a.f0*x;
                    for (Index i=0;i<rows;++i) result[i]+=y[full[i]];
                    return result;
                });
            }

            // Stream one-electron substitutions directly on the retained
            // determinant rows. Never allocate a full CI sector or rank^2 A.
            void streamedAction() const {
                const auto& a=job.a;
                std::map<Occ,Index> index;
                Index row=0;
                for (const auto& b : blocks) for (const auto& d : b.rows)
                    index.emplace(d,row++);
                compute([&](const VectorXd& x) -> VectorXd {
                    VectorXd y=-a.f0*x;
                    for (const auto& [ket,i] : index) {
                        if (i%128==0) CI::check(job.parent.stop);
                        if (!x[i]) continue;
                        for (int q : ket) {
                            const int spin=q/a.m*a.m;
                            y[i]+=a.f(q%a.m,q%a.m)*x[i];
                            if (q%a.m<a.frozen) continue;
                            Occ bra=ket;
                            const int sign=CI::act(bra,q,false);
                            for (int p=a.frozen;p<a.m;++p) {
                                if (p==q%a.m) continue;
                                const int phase=CI::act(bra,p+spin,true);
                                if (!phase) continue;
                                const auto it=index.find(bra);
                                if (it!=index.end())
                                    y[it->second]+=sign*phase*a.f(p,q%a.m)*x[i];
                                CI::act(bra,p+spin,false);
                            }
                        }
                    }
                    return y;
                });
            }
        };
    }

    void caspt2(const Problem& job)
    {
        const Coupled system(job);
        const auto start=Clock::now();
        if (job.out.backend==PTBackend::Reference) system.referenceAction();
        else system.streamedAction();
        job.out.solveSeconds+=seconds(start);
    }
}
