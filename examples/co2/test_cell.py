"""Numerical checks independent of the experimental data and line list."""
import math
import unittest

import numpy as np

import cell
import bend_cell


class GasCell(unittest.TestCase):
    def test_nitrogen_cell(self):
        # Compare molecule counts with HARTCODE table III-1. The source
        # rounds the total pressure and reports four significant digits.
        for case, expected in ((2, 3.393e19), (7, 1.225e21), (11, 1.222e19)):
            count = bend_cell.column(*bend_cell.GAS[case][:3])*6.02214076e23
            self.assertLess(abs(count/expected-1.), .003)

    def test_bend_response(self):
        x = np.arange(570000, 780001)/1000.
        nu = np.array([610., 667., 720.])
        y = bend_cell.response(x, np.full_like(x, .41), nu)
        np.testing.assert_allclose(y, .41, atol=1e-13, rtol=0.)
        # A step at one HWHM has a known weighted fraction on either grid.
        for center, h in zip(nu, [1.6357, 1.33634, 1.5494]):
            step = x < center+h
            expected = .5*(1+math.erf(math.sqrt(math.log(2)))/math.erf(3*math.sqrt(math.log(2))))
            self.assertAlmostEqual(bend_cell.response(x, step, [center])[0], expected, delta=.0001)
        with self.assertRaises(ValueError):
            bend_cell.response(x, x, [779.])

    def test_encounters_and_optical_path(self):
        c6 = 141.496691867664
        distance = cell.encounter_distance(c6)
        self.assertAlmostEqual(distance * 1e9, 35.57, places=2)
        self.assertAlmostEqual(cell.encounter_distance(c6, pressure_pa=204000)/distance, .5)
        speed = math.sqrt(8*1.380649e-23*296.75/(math.pi*(.0440095/6.02214076e23)))
        rate = 2*math.pi*29979245800*cell.collision_width(c6)*102000/101325
        self.assertAlmostEqual(distance*rate/speed, 1.)
        with self.assertRaises(ValueError):
            cell.encounter_distance(c6, pressure_pa=0)

    def test_column_and_width(self):
        # Number density in molecules/m³ times the DTU absorption path in
        # mm. A unit mix-up between mm and cm changes the column tenfold.
        n = 102000 / (1.380649e-23 * 296.75)
        self.assertAlmostEqual(cell.LENGTH_M * 1000, 30.28)
        self.assertAlmostEqual(cell.COLUMN * 6.02214076e23 / (n * 30.28e-3 / 1e4), 1.)
        # Direct Maxwell speed quadrature for the relative motion.
        v = np.linspace(0, 5000, 50001)[1:]
        mu = .0440095 / (2 * 6.02214076e23)
        energy = .5 * mu * v**2
        weight = v**2 * np.exp(-energy/(1.380649e-23 * 296.75))
        c6 = 150 * 4.3597447222060e-18 * (5.29177210544e-11)**6
        radius_squared = (2*c6 / energy)**(1/3)
        rate = n * np.average(v * 1.5 * math.pi * radius_squared, weights=weight)
        actual = cell.collision_width(150) * 102000 / 101325 * (2*math.pi*29979245800.)
        self.assertAlmostEqual(actual/rate, 1., places=10)
        with self.assertRaises(ValueError):
            cell.collision_width(-1)

    def test_ftir_response(self):
        # Unit-area impulse at a mesh edge also detects FFT wraparound.
        dx = .01
        u = np.zeros(637)
        u[0] = 1/dx
        s = cell.instrument(u, dx)
        np.testing.assert_allclose(s, np.sinc(np.arange(len(u))*dx)**2, atol=1e-14)
        self.assertAlmostEqual(s[100], 0.)
        self.assertAlmostEqual(s[50], 4/math.pi**2)

    def test_detector_order(self):
        # A saturated interval inside a detector pixel. Compare against
        # direct quadrature at off-grid sample locations, including a duplicate.
        dx = .01
        optical_depth = np.zeros(1100)
        optical_depth[505:513] = 30.
        loss = -np.expm1(-optical_depth)
        x = cell.START + np.array([5.443, 5.075, 5.443, 1.2])
        def detector(y):
            return cell.sample(cell.instrument(y, dx), x, dx)
        exact = dx * (np.sinc((x-cell.START)[:, None] - np.arange(len(loss))*dx)**2 @ loss)
        np.testing.assert_allclose(detector(loss), exact, atol=2e-9)
        self.assertLess(detector(loss)[1], .081)
        self.assertGreater(-np.expm1(-detector(optical_depth))[1], .9)


if __name__ == '__main__':
    unittest.main()
