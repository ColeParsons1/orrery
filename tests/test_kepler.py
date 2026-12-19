import math
import random
import unittest

from orrery import kepler
from orrery.bodies import AU_KM, GM_SUN

KMS = AU_KM / 86400.0


class TestKeplerEquation(unittest.TestCase):
    def test_solution_satisfies_equation(self):
        rng = random.Random(1)
        for _ in range(3000):
            e = rng.uniform(0.0, 0.99)
            m = rng.uniform(-10.0, 10.0)
            ecc = kepler.solve_kepler(m, e)
            resid = ecc - e * math.sin(ecc) - m
            resid = (resid + math.pi) % (2 * math.pi) - math.pi
            self.assertLess(abs(resid), 1e-12, (e, m))

    def test_rejects_unbound(self):
        with self.assertRaises(ValueError):
            kepler.solve_kepler(1.0, 1.2)


class TestElements(unittest.TestCase):
    def test_round_trip(self):
        rng = random.Random(2)
        for _ in range(300):
            el = dict(a=rng.uniform(0.3, 40.0), e=rng.uniform(0.01, 0.9),
                      inc=rng.uniform(0.05, 3.0), node=rng.uniform(0, 6.2),
                      argp=rng.uniform(0, 6.2), M=rng.uniform(0, 6.2))
            r, v = kepler.elements_to_state(el["a"], el["e"], el["inc"],
                                            el["node"], el["argp"], el["M"],
                                            GM_SUN)
            back = kepler.state_to_elements(r, v, GM_SUN)
            self.assertAlmostEqual(back["a"] / el["a"], 1.0, places=9)
            self.assertAlmostEqual(back["e"], el["e"], places=9)
            self.assertAlmostEqual(back["inc"], el["inc"], places=9)
            for k in ("node", "argp", "M"):
                d = (back[k] - el[k] + math.pi) % (2 * math.pi) - math.pi
                self.assertAlmostEqual(d, 0.0, places=7, msg=k)

    def test_vis_viva_and_energy(self):
        r, v = kepler.elements_to_state(2.0, 0.3, 0.1, 0.2, 0.3, 1.0, GM_SUN)
        rn = math.sqrt(sum(c * c for c in r))
        vn = math.sqrt(sum(c * c for c in v))
        self.assertAlmostEqual(vn, kepler.vis_viva(rn, 2.0, GM_SUN), places=12)

    def test_propagate_full_period_returns_home(self):
        r, v = kepler.elements_to_state(1.3, 0.4, 0.3, 1.0, 2.0, 0.7, GM_SUN)
        r2, v2 = kepler.propagate(r, v, GM_SUN, kepler.period(1.3, GM_SUN))
        for a, b in zip(r + v, r2 + v2):
            self.assertAlmostEqual(a, b, places=10)

    def test_earth_year(self):
        self.assertAlmostEqual(kepler.period(1.0, GM_SUN), 365.2569, places=3)


class TestHohmann(unittest.TestCase):
    def test_earth_to_mars_budget(self):
        h = kepler.hohmann(1.0, 1.523679, GM_SUN)
        self.assertAlmostEqual(h["dv1"] * KMS, 2.94, delta=0.02)
        self.assertAlmostEqual(h["dv2"] * KMS, 2.65, delta=0.02)
        self.assertAlmostEqual(h["t_transfer"], 259.0, delta=1.0)
        self.assertAlmostEqual(math.degrees(h["phase"]), 44.3, delta=0.2)

    def test_inward_transfer_has_negative_burns(self):
        h = kepler.hohmann(1.0, 0.723, GM_SUN)
        self.assertLess(h["dv1"], 0.0)
        self.assertLess(h["dv2"], 0.0)


class TestLambert(unittest.TestCase):
    def test_curtis_example_5_2(self):
        # Curtis, Orbital Mechanics for Engineering Students, ex. 5.2
        # (km, s, Earth mu): v1 = (-5.9925, 1.9254, 3.2456) km/s,
        # v2 = (-3.3125, -4.1966, -0.38529) km/s.
        v1, v2 = kepler.lambert([5000.0, 10000.0, 2100.0],
                                [-14600.0, 2500.0, 7000.0], 3600.0, 398600.0)
        for got, want in zip(v1 + v2, [-5.9925, 1.9254, 3.2456,
                                       -3.3125, -4.1966, -0.38529]):
            self.assertAlmostEqual(got, want, delta=1e-4)

    def test_recovers_propagated_orbits(self):
        mu = GM_SUN
        cases = [  # (a, e, inc, node, argp, M, tof): short, long way, retro
            (1.3, 0.4, 0.3, 0.7, 1.1, 0.2, 300.0),
            (1.0, 0.1, 0.05, 0.0, 0.0, 0.0, 250.0),
            (2.5, 0.6, 0.2, 2.0, 4.0, 3.0, 700.0),
        ]
        for a, e, inc, node, argp, m, tof in cases:
            with self.subTest(a=a, e=e, tof=tof):
                r1, v1 = kepler.elements_to_state(a, e, inc, node, argp, m, mu)
                r2, v2 = kepler.propagate(r1, v1, mu, tof)
                h_z = r1[0] * v1[1] - r1[1] * v1[0]
                s1, s2 = kepler.lambert(r1, r2, tof, mu, prograde=h_z > 0)
                for got, want in zip(s1 + s2, v1 + v2):
                    self.assertAlmostEqual(got, want, delta=1e-10)

    def test_hyperbolic_transfer(self):
        mu = GM_SUN
        r1 = [1.0, 0.0, 0.0]
        v1 = [0.0, 1.6 * math.sqrt(mu), 0.0]    # above escape speed
        r2, v2 = None, None
        # Propagate a hyperbola numerically with tiny Verlet steps.
        r, v, dt = list(r1), list(v1), 0.001
        for _ in range(100000):
            rn = math.sqrt(sum(c * c for c in r))
            acc = [-mu * c / rn ** 3 for c in r]
            v = [v[i] + 0.5 * dt * acc[i] for i in range(3)]
            r = [r[i] + dt * v[i] for i in range(3)]
            rn = math.sqrt(sum(c * c for c in r))
            acc = [-mu * c / rn ** 3 for c in r]
            v = [v[i] + 0.5 * dt * acc[i] for i in range(3)]
        s1, _s2 = kepler.lambert(r1, r, 100.0, mu)
        for got, want in zip(s1, v1):
            self.assertAlmostEqual(got, want, delta=1e-7)

    def test_bad_input(self):
        with self.assertRaises(ValueError):
            kepler.lambert([1, 0, 0], [0, 1, 0], 0.0, GM_SUN)
        with self.assertRaises(ValueError):
            kepler.lambert([1, 0, 0], [2, 0, 0], 100.0, GM_SUN)


if __name__ == "__main__":
    unittest.main()
