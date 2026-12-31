"""Replay the numerical water example offline and check the archived predictions."""

import argparse
import csv
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
BASIS = HERE.parents[1] / "HartreeFock" / "aug-cc-pvtz.1.nw"


def compare(reference, output):
    with reference.open(newline="") as src, output.open(newline="") as result:
        expected = list(csv.reader(src))
        actual = list(csv.reader(result))
    if len(expected) != len(actual) or expected[0] != actual[0]:
        raise ValueError(f"{output.name} changed size or header")
    for line, (before, after) in enumerate(zip(expected[1:], actual[1:]), 2):
        if len(before) != len(after):
            raise ValueError(f"{output.name} row {line} changed size")
        for column, a, b in zip(expected[0], before, after):
            if a == b:
                continue
            if column == "model" or not math.isclose(float(a), float(b), rel_tol=2e-8, abs_tol=2e-9):
                raise ValueError(f"{output.name} row {line} {column} expected {a} but got {b}")
    print(f"{output.name} matched {len(expected)-1} records")


def check(exe, dest):
    for task in ("origins", "spectra", "coupled", "rotation", "herman-wallis", "coupled-top", "isotopes"):
        subprocess.run([exe, task, BASIS, HERE, dest], check=True)
    for name in ("geometry", "origins", "rotors", "bend", "bend-doppler", "stretch",
                 "collisions", "widths", "refined", "losses-296", "coupled-bend",
                 "coupled-stretch", "branches", "stretch-convergence", "hot-rotation",
                 "hw-bend", "hw-stretch", "top-checks", "top-bend", "top-stretch",
                 "isotope-rotation", "hdo-origins"):
        compare(HERE / f"{name}.csv", dest / f"{name}.csv")

    # A delta about a different minimum must never silently change the spectrum.
    for field in HERE.glob("*.field"):
        (dest / field.name).write_bytes(field.read_bytes())
    delta = dest / "delta.field"
    rows = delta.read_text().splitlines()
    header = rows[0].rsplit(" ", 1)[0] + " 1.0"
    for data, message in (([header, *rows[1:]], "same MP2 geometry"),
                          (rows[:-1], "incomplete H2O field"),
                          (["wrong version", *rows[1:]], "matching spherical H2O field")):
        delta.write_text("\n".join(data) + "\n")
        result = subprocess.run([exe, "origins", BASIS, dest, dest / "bad"],
                                capture_output=True, text=True)
        if not result.returncode or message not in result.stderr:
            raise ValueError(f"Expected rejection for {message}, got {result.stderr}")
    print("Mismatched geometry, truncated field and invalid header rejected")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        check(args.executable.resolve(), Path(tmp))
