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


if __name__ == "__main__":
    unittest.main()
