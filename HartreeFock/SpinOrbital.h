#pragma once

namespace HartreeFock {

    enum class Spin
    {
        Alpha,
        Beta
    };

    class SpinOrbital
    {
    public:
        constexpr int interleavedIndex() const noexcept
        {
            return 2 * mo + (spin == Spin::Alpha ? 1 : 0);
        }

        constexpr bool operator==(const SpinOrbital& other) const noexcept
        {
            return spin == other.spin && mo == other.mo;
        }

        constexpr bool operator!=(const SpinOrbital& other) const noexcept
        {
            return !(*this == other);
        }

        Spin spin;
        int mo;
    };

}
