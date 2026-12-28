#pragma once

#include <iterator>

namespace BasisSets {

	struct Entry
	{
		const wchar_t* name;
		const char* file;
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
		{ L"d-aug-cc-pVDZ",   "d-aug-cc-pvdz.0.nw" },
		{ L"d-aug-cc-pVDZ + 1 diffuse layer",  "d-aug-cc-pvdz-extra1.nw" },
		{ L"d-aug-cc-pVDZ + 2 diffuse layers", "d-aug-cc-pvdz-extra2.nw" },
		{ L"d-aug-cc-pVTZ",   "d-aug-cc-pvtz.0.nw" }
	};

	inline constexpr int defaultIndex = 1;    // STO-6G
	inline constexpr int diffuseHIndex = 20;  // 6-311++G** accepts the optional extra p shells.

	constexpr bool valid(int index)
	{
		return index >= 0 && index < static_cast<int>(std::size(catalog));
	}
}
