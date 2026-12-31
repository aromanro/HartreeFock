"""Reproduce the hydrogen and hydrogen fluoride comparisons with hartreefock_hydrogen."""
import argparse
import csv
import math
from pathlib import Path
from statistics import mean
import subprocess

from lyman import check as check_lyman
from rotational import check as check_rotor
from coupled import check as check_coupled

HERE = Path(__file__).resolve().parent
BASIS = HERE.parents[1] / "HartreeFock"


def saved(name):
    with (HERE / name).open(newline="", encoding="ascii") as stream:
        return list(csv.DictReader(stream))


def compare(actual, expected, tolerance, label):
    if not math.isclose(actual, expected, rel_tol=0, abs_tol=tolerance):
        raise ValueError(f"{label} gave {actual}, expected {expected}")


def check(exe, jobs, verify_field=False):
    def run(*args):
        output = subprocess.check_output([exe, *args], text=True)
        return list(csv.DictReader(output.splitlines()))

    observations = saved("hydrogen-lines.csv")
    spherical = saved("hydrogen-spherical.csv")
    for mode, name, extra, flags in [
            ("Spherical", "d-aug-cc-pvtz.0.nw", "4", []),
            ("Cartesian", "d-aug-cc-pvtz.0.nw", "4", ["--cartesian"])]:
        lines = [r for r in run("H", BASIS / name, extra, *flags) if float(r["upper_total_Eh"]) < 0]
        if len(observations) != 5 or len(lines) < 5 or len(spherical) < 5:
            raise ValueError("Missing Lyman line")
        errors = []
        for i, obs in enumerate(observations):
            line = lines[i]
            nm = float(line["vacuum_nm"])
            if int(line["components"]) != 3:
                raise ValueError("Incomplete hydrogen p manifold")
            if mode == "Spherical":
                ref_nm, ref_f = spherical[i]["vacuum_nm"], spherical[i]["oscillator_strength"]
            else:
                ref_nm, ref_f = obs["bundled_nm"], obs["bundled_f"]
            compare(nm, float(ref_nm), 1e-6, mode)
            compare(float(line["oscillator_strength"]), float(ref_f), 1e-7, mode)
            errors.append(abs(nm - 1e7 / float(obs["observed_cm_inv"])))
        print(f"H   {mode:14s} mean absolute error {mean(errors):.6f} nm")
    check_lyman(exe)

    def band(method, grid, *args):
        rows = run("HF", BASIS / "6-31+g_st__st_.1.nw", method, grid, "373.15", *args)
        result = {r["line"]: (float(r["cm_inv"]), float(r["weight"])) for r in rows}
        if len(rows) != 27 or len(result) != 27:
            raise ValueError("Expected 27 distinct HF transitions")
        return result

    measured = saved("hf-lines.csv")
    cases = [
            ("Cartesian", "hf-ccsd-curve.csv", []),
            ("Spherical", "hf-ccsd-spherical-curve.csv", ["--spherical"])]
    if verify_field:
        cases.append(("Spherical CCSD dipole", "hf-ccsd-dipole-curve.csv", ["--spherical", "--finite-field"]))
    for mode, path, flags in cases:
        reference = band("saved", HERE / path)
        fresh = band("CCSD", "31", *flags, "--jobs", str(jobs))
        for key, (cm, weight) in fresh.items():
            compare(cm, reference[key][0], 1e-5, key)
            compare(weight, reference[key][1], 1e-10, key)
        peak = max(w for _, w in fresh.values())
        strength_key = "observed_strength_cm-2_atm-1_373K"
        measured_peak = max(float(r[strength_key]) for r in measured if r[strength_key])
        shifts, relative = [], []
        for row in measured:
            key = row["line"]
            cm, weight = fresh[key]
            if mode == "Cartesian":
                compare(cm, float(row["ccsd_cm_inv"]), 1e-5, key)
            shifts.append(abs(cm - float(row["observed_cm_inv"])))
            if row[strength_key]:
                relative.append(100 * abs(weight / peak - float(row[strength_key]) / measured_peak))
        if len(shifts) != 21 or len(relative) != 14:
            raise ValueError("Missing HF observations")
        print(f"HF  {mode:14s} mean absolute error {mean(shifts):.6f} cm^-1, "
              f"relative strength error {mean(relative):.6f} percentage points")
    check_rotor(exe)
    check_coupled(exe)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--verify-field", action="store_true",
                        help="also recompute the CCSD dipoles and check all 27 radial lines")
    args = parser.parse_args()
    check(args.exe.resolve(), args.jobs, args.verify_field)
