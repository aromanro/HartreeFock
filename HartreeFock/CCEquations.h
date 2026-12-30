#pragma once

#include "CCSpace.h"
#include <string_view>
#include <utility>

namespace HartreeFock::EOM {

    // Factorized spin-orbital CCSD residuals. The same contractions evaluate
    // J*x, J^T*x and the energy gradient at the most recent amplitudes.
    class Equations {
    public:
        explicit Equations(const Space& space, const Eigen::MatrixXd* oneBody = nullptr);

        Eigen::VectorXd evaluate(const Eigen::VectorXd& amplitudes);
        double energy() const { return value[Energy][0]; }
        Eigen::VectorXd action(const Eigen::VectorXd& x, bool transpose = false);
        Eigen::VectorXd gradient(const Eigen::VectorXd& lambda = {});

    private:
        enum Block {
            One, Fov, Foo, Fvv, Oooo, Ooov, Oovv, Ovvo, Ovvv,
            T1, T2, Product, Tau, HalfTau, Fme, Fae, Fmi, FbeFull, FmjFull,
            Wmnij, Wmbej, Mix, Dress, SwapAB, SwapIJ, Both, R1, R2, Energy, Count
        };
        using Label = std::string_view;
        using Vector = Eigen::VectorXd;
        using Buffers = std::array<Vector, Count>;
        struct Term {
            Block out, left, right;
            Label z, x, y;
            double scale;
        };
        const Space& s;
        bool evaluated = false;
        Buffers value, work;
        std::vector<Term> terms;
        struct Ladder {
            std::vector<std::pair<int, int>> pairs;
            Eigen::MatrixXd cache;
        };
        std::array<Ladder, 3> ladders;

        int extent(char c) const { return c < 'i' ? s.v : s.o; }
        void add(Block out, Label z, double factor, Block left, Label x, Block right = One, Label y = "");
        void build(bool twoBody, bool antisymmetric);
        void contract(Vector& dst, Label z, double scale, const Vector& left, Label x,
            const Vector& right, Label y) const;
        Eigen::MatrixXd ladderTile(const Ladder& block, int start, int count) const;
        void ladder(Vector& dst, const Vector& src, Vector* dress = nullptr) const;
        void ringResiduals();
        void permuteResiduals();
        void unpack(const Vector& x, Vector& one, Vector& two, bool canonical) const;
        Vector pack(const Vector& one, const Vector& two, bool canonical) const;
        Vector reverse(const Vector& x, double seed);
    };
}
