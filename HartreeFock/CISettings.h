#pragma once

#include "MRPT2Settings.h"
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace HartreeFock {
    // Orbital columns are zero-based here. Display and profile text are one-based.
    struct CISettings {
        std::vector<int> inactive, active, frozen;
        std::vector<double> weights{1.};   // CASSCF, lowest state first
        static constexpr int minimumSpin = -2, allSpins = -1;
        int twiceSpin = minimumSpin;
        int workspaceMiB = 0;              // zero uses the solver's finite default
        bool followState = false;          // opt in for excited-state scans only
        // These controls apply to CAS parents only. A fixed CASSCF orbital
        // can still be correlated and vice versa.
        MRPT2Method correction = MRPT2Method::None;
        std::vector<int> frozenInactive;
        ShiftKind shift = ShiftKind::None;
        double shiftHartree = 0.;
    };

    // The setup dialog and saved settings share the same strict, locale-independent
    // conversion. A malformed list must never silently select different orbitals.
    namespace CIText {
        template<class T>
        bool number(const std::wstring& text, T& value)
        {
            std::wistringstream in(text);
            in.imbue(std::locale::classic());
            if (!(in >> value)) return false;
            in >> std::ws;
            return in.eof();
        }

        template<class T>
        std::vector<T> list(const std::wstring& text, const char* message)
        {
            std::vector<T> result;
            if (text.find_first_not_of(L" \t\r\n") == std::wstring::npos) return result;
            size_t start = 0;
            for (;;) {
                const auto comma = text.find(L',', start);
                T value;
                if (!number(text.substr(start, comma - start), value))
                    throw std::invalid_argument(message);
                result.push_back(value);
                if (comma == std::wstring::npos) return result;
                start = comma + 1;
            }
        }

        inline std::vector<int> orbitals(const std::wstring& text)
        {
            auto result = list<int>(text, "Enter orbital numbers separated by commas.");
            std::set<int> seen;
            for (int& v : result) {
                if (v <= 0 || !seen.insert(v).second)
                    throw std::invalid_argument("Orbital numbers start at 1 and must be distinct.");
                --v;
            }
            return result;
        }

        inline void validateWeights(const std::vector<double>& values)
        {
            const char* message = "Use nonnegative CASSCF weights with a positive sum, such as 1 or 1, 1.";
            double sum = 0.;
            for (double v : values) {
                if (!(v >= 0.)) throw std::invalid_argument(message);
                sum += v;
            }
            if (!(sum > 0.) || !std::isfinite(sum) ||
                values.size() > static_cast<std::size_t>((std::numeric_limits<int>::max)()))
                throw std::invalid_argument(message);
        }

        inline std::vector<double> weights(const std::wstring& text)
        {
            auto result = list<double>(text, "Enter CASSCF weights separated by commas.");
            validateWeights(result);
            return result;
        }

        inline int spin(const std::wstring& text)
        {
            if (text == L"auto") return CISettings::minimumSpin;
            if (text == L"all") return CISettings::allSpins;
            int value;
            if (!number(text, value) || value < 0)
                throw std::invalid_argument("Enter auto, all or a nonnegative integer for twice the spin.");
            return value;
        }

        inline std::wstring spin(int twiceSpin)
        {
            if (twiceSpin == CISettings::minimumSpin) return L"auto";
            if (twiceSpin == CISettings::allSpins) return L"all";
            return std::to_wstring(twiceSpin);
        }

        inline void validateLists(const CISettings& settings)
        {
            if (settings.active.empty())
                throw std::invalid_argument("Specify at least one active orbital in CI setup.");
            std::set<int> seen;
            for (const auto* list : {&settings.inactive, &settings.active})
                for (int i : *list)
                    if (i < 0 || !seen.insert(i).second)
                        throw std::invalid_argument("Use distinct orbital numbers across the inactive and active lists.");
        }

        inline const wchar_t* correctionName(MRPT2Method method)
        {
            switch (method) {
            case MRPT2Method::None: return L"None";
            case MRPT2Method::StronglyContractedNEVPT2: return L"SC-NEVPT2";
            case MRPT2Method::SingleStateCASPT2: return L"SS-CASPT2";
            case MRPT2Method::PartiallyContractedNEVPT2: return L"PC-NEVPT2";
            default: throw std::invalid_argument("Unknown CAS correction.");
            }
        }

        // Stable profile and setup dialog indices. Old profiles have no
        // correction fields and default to zero throughout.
        inline void readCorrection(CISettings& ci, int method, const std::wstring& frozen,
            int shift, const std::wstring& amount)
        {
            ci.correction = static_cast<MRPT2Method>(method);
            correctionName(ci.correction);
            ci.frozenInactive = orbitals(frozen);
            std::set<int> inactive(ci.inactive.begin(), ci.inactive.end());
            for (int p : ci.frozenInactive)
                if (!inactive.count(p) || ci.correction == MRPT2Method::None)
                    throw std::invalid_argument("Only inactive orbitals may be excluded from a CAS correction.");
            ci.shift = static_cast<ShiftKind>(shift);
            if ((ci.shift != ShiftKind::None && ci.correction != MRPT2Method::SingleStateCASPT2) ||
                shift < 0 || shift > static_cast<int>(ShiftKind::SpectralImaginary) ||
                !number(amount, ci.shiftHartree) || !std::isfinite(ci.shiftHartree) ||
                (ci.shift == ShiftKind::None ? ci.shiftHartree != 0. : ci.shiftHartree <= 0.))
                throw std::invalid_argument("Use a positive CASPT2 shift in hartree or select None.");
        }

        template<class T>
        std::wstring format(const std::vector<T>& values, int offset)
        {
            std::wostringstream out;
            out.imbue(std::locale::classic());
            out << std::setprecision(std::numeric_limits<double>::max_digits10);
            bool first = true;
            for (const auto& value : values) {
                if (!first) out << L", ";
                out << value + offset;
                first = false;
            }
            return out.str();
        }
    }
}
