#include "CCEquations.h"

#include <algorithm>
#include <stdexcept>
#include <string>

namespace HartreeFock::EOM {

    Equations::Equations(const Space& space, const Eigen::MatrixXd* oneBody) : s(space)
    {
        const int o = s.o, v = s.v;
        if (oneBody && (oneBody->rows() != o + v || oneBody->cols() != o + v || !oneBody->allFinite()))
            throw std::invalid_argument("Expected a finite spin-orbital operator");
        const bool antisymmetric = oneBody && !oneBody->isApprox(oneBody->transpose(), 1.e-10);
        if (antisymmetric && !oneBody->isApprox(-oneBody->transpose(), 1.e-10))
            throw std::invalid_argument("Expected a symmetric or antisymmetric spin-orbital operator");
        if (!s.size()) {
            value[Energy] = Vector::Zero(1);
            return;
        }
        value[One] = Vector::Ones(1);
        auto fill = [&](Block block, Label indices) {
            int length = 1;
            for (char c : indices) length *= extent(c);
            value[block].resize(length);
            for (int k = 0; k < length; ++k) {
                int p[4], offset = k;
                for (int i = int(indices.size()) - 1; i >= 0; --i) {
                    const char c = indices[i];
                    p[i] = offset % extent(c) + (c < 'i' ? o : 0);
                    offset /= extent(c);
                }
                if (indices.size() == 4)
                    value[block][k] = s.g(p[0], p[1], p[2], p[3]);
                else
                    value[block][k] = oneBody ? (*oneBody)(p[0], p[1]) :
                        (p[0] == p[1] ? s.eps(p[0]) : 0.);
            }
        };
        fill(Fov, "me");
        fill(Foo, "mi");
        fill(Fvv, "ae");
        if (!oneBody) {
            fill(Oooo, "mnij");
            fill(Ooov, "mnie");
            fill(Oovv, "mnef");
            fill(Ovvo, "mbej");
            fill(Ovvv, "mbef");
            for (int a = 0; a < v; ++a)
                for (int b = a + 1; b < v; ++b)
                    ladders[s.alpha(o + a) + s.alpha(o + b)].pairs.emplace_back(a, b);
            for (auto& block : ladders) {
                const int n = int(block.pairs.size());
                if (n && n <= 2048) block.cache = ladderTile(block, 0, n);
            }
        }
        value[T1].resize(o * v);
        value[T2].resize(o * o * v * v);
        build(!oneBody, antisymmetric);
        for (int k = T1; k < Count; ++k) work[k].resize(value[k].size());
        value[Energy].setZero();
    }

    void Equations::add(Block out, Label z, double factor, Block left, Label x, Block right, Label y)
    {
        int length = 1;
        for (char c : z) length *= extent(c);
        value[out].resize(length);
        terms.push_back({ out, left, right, z, x, y, factor });
    }

    // Stanton et al., JCP 94, 4334 (1991), spin-orbital form. Keep diagonal
    // Fock terms in the residual. Each intermediate is complete before use,
    // so the operations can also be differentiated in reverse order.
    void Equations::build(bool twoBody, bool antisymmetric)
    {
        add(Energy, "", 1, Fov, "ia", T1, "ia");
        if (twoBody) {
            add(Product, "ijab", 1, T1, "ia", T1, "jb");
            add(Tau, "ijab", 1, T2, "ijab");
            add(Tau, "ijab", 1, Product, "ijab");
            add(Tau, "ijab", -1, Product, "ijba");
            add(HalfTau, "ijab", .5, T2, "ijab");
            add(HalfTau, "ijab", .5, Tau, "ijab");
            add(Energy, "", .25, Oovv, "ijab", Tau, "ijab");
        }
        add(Fme, "me", 1, Fov, "me");
        add(Fae, "ae", 1, Fvv, "ae");
        add(Fae, "ae", -.5, T1, "ma", Fov, "me");
        add(Fmi, "mi", 1, Foo, "mi");
        add(Fmi, "mi", .5, T1, "ie", Fov, "me");
        if (twoBody) {
            add(Fme, "me", 1, T1, "nf", Oovv, "mnef");
            add(Fae, "ae", 1, T1, "mf", Ovvv, "mafe");
            add(Fae, "ae", -.5, HalfTau, "mnaf", Oovv, "mnef");
            add(Fmi, "mi", 1, T1, "ne", Ooov, "mnie");
            add(Fmi, "mi", .5, HalfTau, "inef", Oovv, "mnef");
        }

        // Only the bare excitation needs F_ai. Contractions with T use
        // F_ia, which has the opposite sign for a real rotation generator.
        add(R1, "ia", antisymmetric ? -1 : 1, Fov, "ia");
        add(R1, "ia", 1, T1, "ie", Fae, "ae");
        add(R1, "ia", -1, T1, "ma", Fmi, "mi");
        add(R1, "ia", 1, T2, "imae", Fme, "me");
        if (twoBody) {
            add(R1, "ia", 1, T1, "mf", Ovvo, "mafi");
            add(R1, "ia", -.5, T2, "imef", Ovvv, "maef");
            add(R1, "ia", -.5, T2, "mnae", Ooov, "mnie");
        }

        add(FbeFull, "be", 1, Fae, "be");
        add(FbeFull, "be", -.5, T1, "mb", Fme, "me");
        add(FmjFull, "mj", 1, Fmi, "mj");
        add(FmjFull, "mj", .5, T1, "je", Fme, "me");
        add(SwapAB, "ijab", 1, T2, "ijae", FbeFull, "be");
        add(SwapIJ, "ijab", -1, T2, "imab", FmjFull, "mj");

        if (twoBody) {
            // The identical tau*C*tau terms from W_mnij and W_abef are
            // combined here. The bare virtual ladder is applied in pair space.
            add(Wmnij, "mnij", 1, Oooo, "mnij");
            add(Wmnij, "mnij", 1, T1, "je", Ooov, "mnie");
            add(Wmnij, "mnij", -1, T1, "ie", Ooov, "mnje");
            add(Wmnij, "mnij", .5, Tau, "ijef", Oovv, "mnef");
            add(Mix, "jnfb", .5, T2, "jnfb");
            add(Mix, "jnfb", 1, Product, "jnfb");
            add(Wmbej, "mbej", 1, Ovvo, "mbej");
            add(Wmbej, "mbej", 1, T1, "jf", Ovvv, "mbef");
            add(Wmbej, "mbej", 1, T1, "nb", Ooov, "mnje");
            add(Wmbej, "mbej", -1, Mix, "jnfb", Oovv, "mnef");

            add(R2, "ijab", 1, Oovv, "ijab");
            add(R2, "ijab", .5, Tau, "mnab", Wmnij, "mnij");
            add(Dress, "ijma", .5, Tau, "ijef", Ovvv, "maef");
            add(SwapAB, "ijab", 1, T1, "mb", Dress, "ijma");
            add(SwapAB, "ijab", -1, T1, "ma", Ooov, "ijmb");
            add(SwapIJ, "ijab", -1, T1, "ie", Ovvv, "jeab");
            add(Both, "ijab", 1, T2, "imae", Wmbej, "mbej");
            add(Both, "ijab", -1, Product, "imea", Ovvo, "mbej");
            add(R2, "ijab", 1, Both, "ijab");
            add(R2, "ijab", -1, Both, "jiab");
            add(R2, "ijab", -1, Both, "ijba");
            add(R2, "ijab", 1, Both, "jiba");
        }
        add(R2, "ijab", 1, SwapAB, "ijab");
        add(R2, "ijab", -1, SwapAB, "ijba");
        add(R2, "ijab", 1, SwapIJ, "ijab");
        add(R2, "ijab", -1, SwapIJ, "jiab");
    }

    // Every index occurs twice across z, x and y. Reshape each contraction
    // into (free x, summed) * (summed, free y). Reordering the same labels
    // computes either adjoint without deriving a second set of CC equations.
    void Equations::contract(Vector& dst, Label z, double scale, const Vector& left, Label x,
        const Vector& right, Label y) const
    {
        if (y.empty() && x == z) {
            dst += (scale * right[0]) * left;
            return;
        }
        std::string i, j, k;
        for (char c : x) (y.find(c) == Label::npos ? i : k).push_back(c);
        for (char c : y) if (x.find(c) == Label::npos) j.push_back(c);

        auto offsets = [&](Label shape, Label group) {
            std::vector<int> index(1, 0);
            for (char c : group) {
                int stride = 1;
                for (auto pos = shape.find(c) + 1; pos < shape.size(); ++pos)
                    stride *= extent(shape[pos]);
                const int old = int(index.size());
                index.resize(old * extent(c));
                for (int a = 1; a < extent(c); ++a)
                    for (int b = 0; b < old; ++b)
                        index[a * old + b] = index[b] + a * stride;
            }
            return index;
        };
        auto matrix = [&](const Vector& data, Label shape, Label rows, Label cols) {
            const auto row = offsets(shape, rows), col = offsets(shape, cols);
            Eigen::MatrixXd m(row.size(), col.size());
            double* out = m.data();
            for (int c : col)
                for (int r : row) *out++ = data[r + c];
            return m;
        };
        const auto row = offsets(z, i), col = offsets(z, j);
        if (y.empty()) {
            const auto src = offsets(x, i);
            const double factor = scale * right[0];
            for (size_t r = 0; r < row.size(); ++r) dst[row[r]] += factor * left[src[r]];
            return;
        }
        const Eigen::MatrixXd product = matrix(left, x, i, k) * matrix(right, y, k, j);
        const double* p = product.data();
        for (int c : col)
            for (int r : row) dst[r + c] += scale * *p++;
    }

    Eigen::MatrixXd Equations::ladderTile(const Ladder& block, int start, int count) const
    {
        Eigen::MatrixXd tile(count, block.pairs.size());
        for (int q = 0; q < tile.cols(); ++q) {
            const auto [e, f] = block.pairs[q];
            for (int p = 0; p < count; ++p) {
                const auto [a, b] = block.pairs[start + p];
                tile(p, q) = s.g(s.o + a, s.o + b, s.o + e, s.o + f);
            }
        }
        return tile;
    }

    // 1/2 sum_ef <ab||ef> X_ijef is self-adjoint on the ordered tensors.
    // For the ground-state residual only, dress != nullptr means X=tau.
    // In this case share the packed tau between the two virtual-pair
    // contractions and compute only the i<j sector consumed by pack().
    // The Jacobian and its adjoint still use every ordered hole pair.
    void Equations::ladder(Vector& dst, const Vector& src, Vector* dress) const
    {
        const int o=s.o, v=s.v;
        for (int sector=0;sector<3;++sector) {
            const auto& block=ladders[sector];
            const int n = int(block.pairs.size());
            if (!n) continue;
            std::vector<int> holes;
            for (int i=0;i<o;++i) for (int j=0;j<o;++j)
                if (!dress || (i<j && s.alpha(i)+s.alpha(j)==sector))
                    holes.push_back(i*o+j);
            if (holes.empty()) continue;
            Eigen::MatrixXd in(n, holes.size());
            for (int h = 0; h < in.cols(); ++h) {
                const double* x = src.data() + holes[h] * v * v;
                for (int p = 0; p < n; ++p) {
                    const auto [a, b] = block.pairs[p];
                    in(p, h) = .5 * (x[a * v + b] - x[b * v + a]);
                }
            }
            if (dress) {
                // Dress[ijma] = 1/2 sum_ef tau[ijef] <ma||ef>.
                // Both tensors are antisymmetric in e,f. Restore all i,j
                // because Dress feeds both the residual and the Jacobian.
                std::vector<int> rows;
                for (int m=0;m<o;++m) for (int a=0;a<v;++a)
                    if (s.alpha(m)+s.alpha(o+a)==sector) rows.push_back(m*v+a);
                Eigen::MatrixXd integrals(n,rows.size());
                for (int k=0;k<integrals.cols();++k) {
                    const double* g=value[Ovvv].data()+rows[k]*v*v;
                    for (int p=0;p<n;++p) {
                        const auto [e,f]=block.pairs[p];
                        integrals(p,k)=g[e*v+f];
                    }
                }
                const Eigen::MatrixXd dressed=integrals.transpose()*in;
                for (int h=0;h<dressed.cols();++h) {
                    const int ij=holes[h], ji=(ij%o)*o+ij/o;
                    for (int k=0;k<dressed.rows();++k) {
                        (*dress)[ij*o*v+rows[k]]=dressed(k,h);
                        (*dress)[ji*o*v+rows[k]]=-dressed(k,h);
                    }
                }
            }
            const int step = block.cache.size() ? n : 128;
            for (int start = 0; start < n; start += step) {
                s.check();
                const int count = (std::min)(step, n - start);
                Eigen::MatrixXd out(count, in.cols());
                if (block.cache.size()) out.noalias() = block.cache * in;
                else out.noalias() = ladderTile(block, start, count) * in;
                for (int h = 0; h < out.cols(); ++h) {
                    double* y = dst.data() + holes[h] * v * v;
                    for (int p = 0; p < count; ++p) {
                        const auto [a, b] = block.pairs[start + p];
                        y[a * v + b] += out(p, h);
                        y[b * v + a] -= out(p, h);
                    }
                }
            }
        }
    }

    // Occupied-virtual pairs conserve spin transfer d = spin(i)-spin(a).
    // Each of the two ring contractions is a product of three independent
    // blocks. Keep W complete for subsequent tangent and adjoint actions.
    void Equations::ringResiduals()
    {
        const int o=s.o, v=s.v;
        std::array<std::vector<std::pair<int,int>>,3> transfer;
        for (int i=0;i<o;++i) for (int a=0;a<v;++a)
            transfer[1+s.alpha(i)-s.alpha(o+a)].emplace_back(i,a);
        auto ijab=[o,v](int i,int j,int a,int b) { return ((i*o+j)*v+a)*v+b; };
        auto mbej=[o,v](int m,int b,int e,int j) { return ((m*v+b)*v+e)*o+j; };
        for (int d=-1;d<=1;++d) {
            s.check();
            const auto& plus=transfer[1+d];
            const auto& minus=transfer[1-d];
            const int p=int(plus.size()), q=int(minus.size());
            if (!p || !q) continue;
            // W[mbej] -= sum_nf Mix[jnfb] <mn||ef>.
            // (j,b) and (m,e) have transfer d, (n,f) has -d.
            Eigen::MatrixXd left(p,q),right(q,p),w(p,p);
            for (int k=0;k<q;++k) {
                const auto [n,f]=minus[k];
                for (int r=0;r<p;++r) {
                    const auto [j,b]=plus[r];
                    left(r,k)=value[Mix][ijab(j,n,f,b)];
                }
            }
            for (int c=0;c<p;++c) {
                const auto [m,e]=plus[c];
                for (int k=0;k<q;++k) {
                    const auto [n,f]=minus[k];
                    right(k,c)=value[Oovv][ijab(m,n,e,f)];
                }
                for (int r=0;r<p;++r) {
                    const auto [j,b]=plus[r];
                    w(r,c)=value[Wmbej][mbej(m,b,e,j)];
                }
            }
            w.noalias()-=left*right;
            // Both[ijab] = sum_me T2[imae] W[mbej].
            for (int c=0;c<p;++c) {
                const auto [m,e]=plus[c];
                for (int r=0;r<p;++r) {
                    const auto [j,b]=plus[r];
                    value[Wmbej][mbej(m,b,e,j)]=w(r,c);
                }
                for (int k=0;k<q;++k) {
                    const auto [i,a]=minus[k];
                    right(k,c)=value[T2][ijab(i,m,a,e)];
                }
            }
            left.noalias()=w*right.transpose();
            for (int k=0;k<q;++k) {
                const auto [i,a]=minus[k];
                for (int r=0;r<p;++r) {
                    const auto [j,b]=plus[r];
                    value[Both][ijab(i,j,a,b)]=left(r,k);
                }
            }
        }
        // Product[imea] = T1[ie] T1[ma]. Contract in two stages using
        // the unused tangent workspace of shape o*o*o*v.
        auto& tmp=work[Dress];
        tmp.setZero();
        contract(tmp,"mibj",1.,value[T1],"ie",value[Ovvo],"mbej");
        contract(value[Both],"ijab",-1.,value[T1],"ma",tmp,"mibj");
    }

    // R2 is a terminal result. Apply the last eight permutations only
    // at the independent determinant coordinates read by pack().
    void Equations::permuteResiduals()
    {
        const int o=s.o,v=s.v;
        const auto& both=value[Both];
        const auto& ab=value[SwapAB];
        const auto& ij=value[SwapIJ];
        for (int k=s.singles;k<s.size();++k) {
            const auto [i,a,j,b]=s.states[k];
            const int x=(i*o+j)*v*v, y=(j*o+i)*v*v;
            const int u=a*v+b, w=b*v+a;
            double& r=value[R2][x+u];
            r+=both[x+u]; r-=both[y+u]; r-=both[x+w]; r+=both[y+w];
            r+=ab[x+u]; r-=ab[x+w];
            r+=ij[x+u]; r-=ij[y+u];
        }
    }

    void Equations::unpack(const Vector& x, Vector& one, Vector& two, bool canonical) const
    {
        if (x.size() != s.size()) throw std::invalid_argument("Incorrect CCSD vector size");
        one.setZero();
        two.setZero();
        for (int k = 0; k < s.size(); ++k) {
            const auto [i, a, j, b] = s.states[k];
            if (j < 0) one[i * s.v + a] = x[k];
            else {
                const int ij = (i * s.o + j) * s.v * s.v, ji = (j * s.o + i) * s.v * s.v;
                two[ij + a * s.v + b] = x[k];
                if (!canonical) {
                    two[ji + b * s.v + a] = x[k];
                    two[ij + b * s.v + a] = two[ji + a * s.v + b] = -x[k];
                }
            }
        }
    }

    Eigen::VectorXd Equations::pack(const Vector& one, const Vector& two, bool canonical) const
    {
        Vector x(s.size());
        for (int k = 0; k < s.size(); ++k) {
            const auto [i, a, j, b] = s.states[k];
            if (j < 0) x[k] = one[i * s.v + a];
            else {
                const int ij = (i * s.o + j) * s.v * s.v, ji = (j * s.o + i) * s.v * s.v;
                x[k] = two[ij + a * s.v + b];
                if (!canonical)
                    x[k] += two[ji + b * s.v + a] - two[ij + b * s.v + a] - two[ji + a * s.v + b];
            }
        }
        return x;
    }

    Eigen::VectorXd Equations::evaluate(const Vector& amplitudes)
    {
        s.check();
        evaluated = false;
        unpack(amplitudes, value[T1], value[T2], false);
        for (int k = Product; k < Count; ++k) value[k].setZero();
        const bool blocked=s.useSpinBlocks() && value[Tau].size();
        for (const auto& t : terms) {
            if (blocked) {
                if (t.out==Wmbej && t.left==Mix) { ringResiduals(); continue; }
                if (t.out==Both) continue;  // already computed with Wmbej
                if (t.out==Dress) { ladder(value[R2],value[Tau],&value[Dress]); continue; }
                if (t.out==R2 && (t.left==Both || t.left==SwapAB || t.left==SwapIJ)) continue;
            }
            contract(value[t.out], t.z, t.scale, value[t.left], t.x, value[t.right], t.y);
        }
        if (blocked) permuteResiduals();
        else if (value[Tau].size()) ladder(value[R2], value[Tau]);
        evaluated = true;
        return pack(value[R1], value[R2], true);
    }

    Eigen::VectorXd Equations::action(const Vector& x, bool transpose)
    {
        if (!evaluated) throw std::logic_error("Evaluate CCSD amplitudes before applying the Jacobian");
        if (x.size() != s.size()) throw std::invalid_argument("Incorrect EOM vector size");
        if (!s.size()) return {};
        if (transpose) return reverse(x, 0.);
        s.check();
        unpack(x, work[T1], work[T2], false);
        for (int k = Product; k < Count; ++k) work[k].setZero();
        for (const auto& t : terms) {
            if (t.left >= T1)
                contract(work[t.out], t.z, t.scale, work[t.left], t.x, value[t.right], t.y);
            if (t.right >= T1)
                contract(work[t.out], t.z, t.scale, value[t.left], t.x, work[t.right], t.y);
        }
        if (value[Tau].size()) ladder(work[R2], work[Tau]);
        return pack(work[R1], work[R2], true);
    }

    Eigen::VectorXd Equations::reverse(const Vector& x, double seed)
    {
        s.check();
        for (int k = T1; k < Count; ++k) work[k].setZero();
        if (x.size()) unpack(x, work[R1], work[R2], true);
        work[Energy][0] = seed;
        if (value[Tau].size() && x.size()) ladder(work[Tau], work[R2]);
        for (auto it = terms.rbegin(); it != terms.rend(); ++it) {
            const auto& t = *it;
            if (t.left >= T1)
                contract(work[t.left], t.x, t.scale, work[t.out], t.z, value[t.right], t.y);
            if (t.right >= T1)
                contract(work[t.right], t.y, t.scale, work[t.out], t.z, value[t.left], t.x);
        }
        return pack(work[T1], work[T2], false);
    }

    Eigen::VectorXd Equations::gradient(const Vector& lambda)
    {
        if (!evaluated) throw std::logic_error("Evaluate CCSD amplitudes before taking a gradient");
        if (!s.size()) return {};
        return reverse(lambda, 1.);
    }

}
