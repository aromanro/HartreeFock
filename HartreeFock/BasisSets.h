#pragma once

#include "Basis.h"

#include <algorithm>
#include <array>
#include <iterator>
#include <vector>

namespace BasisSets {

	inline constexpr int sto3gIndex = 0;
	inline constexpr int defaultIndex = 1;    // STO-6G
	inline constexpr int diffuseHIndex = 20;  // 6-311++G** accepts the optional extra p shells.
	inline constexpr int augVDZIndex = 23;
	inline constexpr int augVTZIndex = 28;
	inline constexpr int hydrogenETIndex = 31;

	struct Entry
	{
		const wchar_t* name;
		const char* file;
		int fallback = defaultIndex;
	};

	// Positions are saved in the "Basis" profile setting. Append new sets at the end.
	inline constexpr Entry catalog[] = {
		{ L"STO-3G",          "sto3g.txt" },
		{ L"STO-6G",          "sto6g.txt" },
		{ L"3-21G",           "3-21g.1.nw" },
		{ L"6-21G",           "6-21g.1.nw" },
		{ L"6-31G",           "6-31g.1.nw" },
		{ L"6-31G*",          "6-31g_st_.1.nw" },
		{ L"6-31+G**",        "6-31+g_st__st_.1.nw" },
		{ L"6-31+G",          "6-31+g.1.nw" },
		{ L"6-31+G*",         "6-31+g_st_.1.nw" },
		{ L"6-31++G",         "6-31++g.1.nw" },
		{ L"6-31++G*",        "6-31++g_st_.1.nw" },
		{ L"6-31++G**",       "6-31++g_st__st_.1.nw" },
		{ L"6-311G",          "6-311g.0.nw" },
		{ L"6-311G*",         "6-311g_st_.0.nw" },
		{ L"6-311G**",        "6-311g_st__st_.0.nw" },
		{ L"6-311+G",         "6-311+g.0.nw" },
		{ L"6-311+G*",        "6-311+g_st_.0.nw" },
		{ L"6-311+G**",       "6-311+g_st__st_.0.nw" },
		{ L"6-311++G",        "6-311++g.0.nw" },
		{ L"6-311++G*",       "6-311++g_st_.0.nw" },
		{ L"6-311++G**",      "6-311++g_st__st_.0.nw" },
		{ L"DZ",              "dz (dunning-hay).0.nw" },
		{ L"DZP",             "dzp (dunning-hay).0.nw" },
		{ L"aug-cc-pVDZ",     "aug-cc-pvdz.1.nw" },
		{ L"d-aug-cc-pVDZ",   "d-aug-cc-pvdz.0.nw", augVDZIndex },
		{ L"d-aug-cc-pVDZ + 1 diffuse layer",  "d-aug-cc-pvdz-extra1.nw", augVDZIndex },
		{ L"d-aug-cc-pVDZ + 2 diffuse layers", "d-aug-cc-pvdz-extra2.nw", augVDZIndex },
		{ L"d-aug-cc-pVTZ",   "d-aug-cc-pvtz.0.nw", augVTZIndex },
		{ L"aug-cc-pVTZ",     "aug-cc-pvtz.1.nw" },
		{ L"aug-cc-pCVDZ",    "aug-cc-pcvdz.0.nw", augVDZIndex },
		{ L"aug-cc-pCVTZ",    "aug-cc-pcvtz.0.nw", augVTZIndex },
		{ L"H even-tempered (19s, 20p)", "hydrogen-et.nw" }
	};

	using Library = std::array<Chemistry::Basis, std::size(catalog)>;

	constexpr bool valid(int index)
	{
		return index >= 0 && index < static_cast<int>(std::size(catalog));
	}

	inline std::vector<int> compatible(const Library& loaded, unsigned first, unsigned second)
	{
		std::vector<int> indices;
		for (int i = 0; valid(i); ++i)
			if (loaded[i].Supports(first, second)) indices.push_back(i);
		return indices;
	}

	// Preserve the current choice, then try the matching augmented valence set.
	inline int select(const std::vector<int>& choices, int current)
	{
		if (choices.empty()) return -1;
		const int fallback = valid(current) ? catalog[current].fallback : defaultIndex;
		for (int index : { current, fallback, defaultIndex })
			if (std::find(choices.begin(), choices.end(), index) != choices.end()) return index;
		return choices.front();
	}
}
