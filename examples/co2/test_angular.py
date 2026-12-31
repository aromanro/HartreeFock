"""Check the CO2 command line against archived energies, intensities and basis labels."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
PURE = HERE / "spherical"
MP2 = PURE / "mp2.field"
DELTA = PURE / "delta.field"
CART_MP2 = HERE / "mp2-avtz-full.field"
CART_DELTA = HERE / "ccsd-t-minus-mp2-avdz.field"
BASIS = HERE.parents[1] / "HartreeFock/aug-cc-pvtz.1.nw"
EXE = HERE.parents[1] / "obj/co2-build/examples/co2/Release/hartreefock_co2.exe"


class AngularTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.out = self.work / "origins.csv"

    def invoke(self, *args, error=None):
        result = subprocess.run([EXE, *args], cwd=self.work, text=True, capture_output=True)
        if error is None:
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0, args)
            self.assertIn(error, result.stderr)
            self.assertFalse(self.out.exists(), "Invalid input produced an output file")

    def test_origins(self):
        with (PURE / "origins.csv").open(newline="") as stream:
            reference = list(csv.DictReader(stream))
        for mode, mp2, delta in (("spherical", MP2, DELTA), ("cartesian", CART_MP2, CART_DELTA)):
            expected = {r["band"]: r for r in reference if r["model"] == mode and r["cutoff"] == "8"}
            self.assertEqual(len(expected), 6)
            for args in ([], ["--" + mode]):
                with self.subTest(mode=mode, args=args):
                    self.invoke("origins", mp2, self.out, delta, "8", *args)
                    with self.out.open(newline="") as stream:
                        actual = {r["band"]: r for r in csv.DictReader(stream)}
                    self.assertEqual(actual.keys(), expected.keys())
                    for band, row in actual.items():
                        for key in ("cm_inv", "km_mol"):
                            self.assertAlmostEqual(float(row[key]), float(expected[band][key]), delta=1e-6)

    def test_incompatible_fields(self):
        for mp2, delta in ((MP2, CART_DELTA), (CART_MP2, DELTA)):
            for mode in ("origins", "spectrum", "diagnose"):
                self.invoke(mode, mp2, self.out, delta, error="angular convention")
            self.invoke("bend", mp2, delta, self.out, error="angular convention")
            self.invoke("preset", BASIS, mp2, delta, self.out, error="angular convention")

    def test_flags(self):
        self.invoke("origins", MP2, self.out, "--cartesian", error="angular convention")
        self.invoke("origins", CART_MP2, self.out, "--spherical", error="angular convention")
        self.invoke("origins", MP2, self.out, "--cartesian", "--spherical", error="only one")
        self.invoke("harmonic", BASIS, CART_MP2, self.out, "--spherical", error="angular convention")

    def test_coupled_limits(self):
        for count in ("0", "1", "3.5", "601"):
            self.invoke("spectrum", MP2, self.out, DELTA, "--coupled", count,
                        error="number of coupled VCI states")
        self.invoke("spectrum", MP2, self.out, DELTA, "--no-coriolis",
                    error="--coupled states")

    def test_hybrid(self):
        # Exercise the hybrid header parser without new electronic calculations.
        hybrid = self.work / "hybrid.field"
        _, data = MP2.read_text().split("\n", 1)
        header = 'CO2-hybrid-v1 "harmonic spherical tz / higher orders and dipole {}dz"\n'
        hybrid.write_text(header.format("") + data)
        self.invoke("origins", hybrid, self.out, DELTA, error="Mixed angular conventions")
        hybrid.write_text(header.format("spherical ") + data)
        self.invoke("origins", hybrid, self.out, CART_DELTA, error="angular convention")
        self.invoke("origins", hybrid, self.out, DELTA, "--spherical")


if __name__ == "__main__":
    if len(sys.argv) > 1 and not sys.argv[1].startswith("-"):
        EXE = Path(sys.argv.pop(1)).resolve()
    unittest.main()
