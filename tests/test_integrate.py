import math
import unittest

from orrery import kepler
from orrery.bodies import Body, GM, GM_SUN, solar_system
from orrery.integrate import Burn, Simulation, total_energy
from datetime import datetime


def two_body(e=0.3, a=1.0, m2=None):
    """Sun + one planet on an eccentric orbit, barycentric."""
    m2 = GM["Jupiter"] if m2 is None else m2
    mu = GM_SUN + m2
    r, v = kepler.elements_to_state(a, e, 0.2, 0.5, 1.1, 0.0, mu)
    f1, f2 = m2 / mu, GM_SUN / mu
    sun = Body("Sun", GM_SUN, [-f1 * c for c in r], [-f1 * c for c in v])
    pl = Body("P", m2, [f2 * c for c in r], [f2 * c for c in v])
    return [sun, pl], mu, r, v


def rel(bodies):
    s, p = bodies
    return ([p.pos[i] - s.pos[i] for i in range(3)],
            [p.vel[i] - s.vel[i] for i in range(3)])


class TestTwoBodyAgainstKepler(unittest.TestCase):
    def _check(self, integrator, dt, orbits=5, e=0.3, tol=1e-3):
        bodies, mu, r0, v0 = two_body(e=e)
        sim = Simulation(bodies, dt, integrator)
        per = kepler.period(1.0, mu)
        worst = 0.0
        for k in range(1, orbits + 1):
            sim.run(per * k - sim.t)
            r_ref, _ = kepler.propagate(r0, v0, mu, sim.t)
            r_num, _ = rel(sim.bodies)
            err = math.sqrt(sum((a - b) ** 2 for a, b in zip(r_num, r_ref)))
            worst = max(worst, err)
        # error measured as a fraction of the semi-major axis (1 AU)
        self.assertLess(worst, tol, "%s worst error %.2e AU" % (integrator, worst))
        return worst

    def test_yoshida_tracks_kepler_within_0p1_percent(self):
        self._check("yoshida", 1.0)

    def test_leapfrog_tracks_kepler_within_0p1_percent(self):
        self._check("leapfrog", 0.1)

    def test_high_eccentricity_yoshida(self):
        self._check("yoshida", 0.25, orbits=4, e=0.7)

    def test_fourth_order_convergence(self):
        # Halving dt should cut the Yoshida error by ~2^4.
        e1 = self._check("yoshida", 4.0, orbits=2, tol=1.0)
        e2 = self._check("yoshida", 2.0, orbits=2, tol=1.0)
        self.assertGreater(e1 / e2, 10.0)

    def test_sixth_order_convergence_and_accuracy(self):
        from orrery.integrate import _YC, _YD, _Y6C, _Y6D
        # Coefficients of a consistent method sum to one step.
        for cs, ds in ((_YC, _YD), (_Y6C, _Y6D)):
            self.assertAlmostEqual(sum(cs), 1.0, places=14)
            self.assertAlmostEqual(sum(ds), 1.0, places=14)
        # Halving dt cuts the error by ~2^6 = 64.
        e1 = self._check("yoshida6", 8.0, orbits=2, tol=1.0)
        e2 = self._check("yoshida6", 4.0, orbits=2, tol=1.0)
        self.assertGreater(e1 / e2, 40.0)
        # At equal force evaluations (7 vs 3 per step) it beats 4th order.
        e4 = self._check("yoshida", 4.0 * 3 / 7, orbits=2, tol=1.0)
        self.assertLess(e2, e4)


class TestConservation(unittest.TestCase):
    def test_energy_drift_inner_system(self):
        sim = Simulation(solar_system(datetime(2026, 12, 18),
                                      ("Sun", "Mercury", "Venus", "Earth",
                                       "Moon", "Mars")), 0.25)
        worst = 0.0
        while sim.t < 2 * 365.25:
            sim.run(10.0)
            worst = max(worst, abs(sim.energy_error()))
        self.assertLess(worst, 1e-6)

    def test_energy_drift_full_solar_system(self):
        sim = Simulation(solar_system(datetime(2026, 12, 18),
                                      ("Sun", "Mercury", "Venus", "Earth",
                                       "Mars", "Jupiter", "Saturn", "Uranus",
                                       "Neptune")), 2.0)
        worst = 0.0
        while sim.t < 20 * 365.25:
            sim.run(50.0)
            worst = max(worst, abs(sim.energy_error()))
        self.assertLess(worst, 1e-6)
        self.assertLess(sim.momentum_error(), 1e-12)
        self.assertLess(sim.angular_momentum_error(), 1e-12)

    def test_leapfrog_energy_bounded_not_growing(self):
        bodies, mu, _, _ = two_body(e=0.1)
        sim = Simulation(bodies, 0.1, "leapfrog")
        per = kepler.period(1.0, mu)
        errs = []
        sim.run(20 * per, record_every=1.0,
                callback=lambda s: errs.append(abs(s.energy_error())))
        n = len(errs) // 20
        first, last = max(errs[:2 * n]), max(errs[-2 * n:])
        self.assertLess(max(errs), 1e-6)
        # symplectic: the error oscillates with a fixed envelope instead of
        # growing secularly from the first orbits to the last
        self.assertLess(last, 1.5 * first)


class TestCircularOrbit(unittest.TestCase):
    def test_radius_and_period_stable(self):
        r = 2.5
        v = math.sqrt(GM_SUN / r)
        sun = Body("Sun", GM_SUN, [0, 0, 0], [0, 0, 0])
        tp = Body("tp", 0.0, [r, 0, 0], [0, v, 0])
        sim = Simulation([sun, tp], 2.0)
        per = kepler.period(r, GM_SUN)
        radii = []
        sim.run(50 * per, record_every=10.0,
                callback=lambda s: radii.append(math.hypot(*s.bodies[1].pos[:2])))
        self.assertLess(max(abs(x / r - 1.0) for x in radii), 1e-6)
        # after exactly 50 periods the particle is back at its start
        x, y, _ = sim.bodies[1].pos
        self.assertLess(math.hypot(x - r, y), 1e-4 * r)


class TestMechanics(unittest.TestCase):
    def test_time_reversibility(self):
        bodies, _, _, _ = two_body(e=0.5)
        start = [list(b.pos) for b in bodies]
        sim = Simulation(bodies, 1.0, "leapfrog")
        sim.run(400.0)
        for b in bodies:
            b.vel = [-c for c in b.vel]
        sim2 = Simulation(bodies, 1.0, "leapfrog")
        sim2.run(400.0)
        for b, p in zip(bodies, start):
            for a, c in zip(b.pos, p):
                self.assertAlmostEqual(a, c, places=10)

    def test_test_particles_exert_no_force(self):
        sun = Body("Sun", GM_SUN, [0, 0, 0], [0, 0, 0])
        tp = Body("tp", 0.0, [1, 0, 0], [0, 0.017, 0])
        sim = Simulation([sun, tp], 1.0)
        sim.run(100.0)
        self.assertEqual(sun.pos, [0.0, 0.0, 0.0])

    def test_attractor_restriction(self):
        sun = Body("Sun", GM_SUN, [0, 0, 0], [0, 0, 0])
        jup = Body("Jupiter", GM["Jupiter"], [1.2, 0, 0], [0, 0.0157, 0])
        free = Body("free", 0.0, [1, 0, 0], [0, math.sqrt(GM_SUN), 0])
        sun_only = Body("sun_only", 0.0, [1, 0, 0], [0, math.sqrt(GM_SUN), 0])
        sim = Simulation([sun, jup, free, sun_only], 0.5,
                         attractors={3: [0]})
        sim.run(50.0)
        # The Sun-only particle stays on its circle; the free one does not.
        self.assertAlmostEqual(math.hypot(*sun_only.pos[:2]), 1.0, delta=1e-4)
        self.assertGreater(abs(math.hypot(*free.pos[:2]) - 1.0), 1e-3)

    def test_burn_lands_exactly_on_epoch(self):
        sun = Body("Sun", GM_SUN, [0, 0, 0], [0, 0, 0])
        tp = Body("tp", 0.0, [1, 0, 0], [0, math.sqrt(GM_SUN), 0])
        burn = Burn(10.3, "tp", 0.001)
        sim = Simulation([sun, tp], 1.0, burns=[burn])
        sim.run(20.0)
        self.assertAlmostEqual(burn.applied_at, 10.3, places=9)
        speed_before = math.sqrt(GM_SUN)
        el = kepler.state_to_elements(tp.pos, tp.vel, GM_SUN)
        self.assertGreater(el["a"], 1.0)   # prograde burn raised the orbit
        self.assertAlmostEqual(
            kepler.vis_viva(1.0, el["a"], GM_SUN), speed_before + 0.001,
            places=9)

    def test_energy_function_matches_two_body_formula(self):
        bodies, mu, r, v = two_body(e=0.2)
        m1, m2 = bodies[0].gm, bodies[1].gm
        reduced = m1 * m2 / mu
        eps = 0.5 * sum(c * c for c in v) - mu / math.sqrt(sum(c * c for c in r))
        self.assertAlmostEqual(total_energy(bodies) / (reduced * eps), 1.0,
                               places=10)

    def test_bad_arguments(self):
        with self.assertRaises(ValueError):
            Simulation([], 1.0, "euler")
        with self.assertRaises(ValueError):
            Simulation([], 0.0)


class TestRelativity(unittest.TestCase):
    def test_mercury_perihelion_advance(self):
        # Sun + Mercury over 41 orbits, with and without the 1PN term; the
        # difference in perihelion longitude must match the textbook
        # 6 pi GM / (c^2 a (1 - e^2)) per orbit (42.98 arcsec/century).
        from orrery.integrate import C_AU_PER_DAY
        a, e = 0.38709927, 0.20563593
        mu = GM_SUN + GM["Mercury"]
        per = kepler.period(a, mu)

        def perihelion(rel):
            r, v = kepler.elements_to_state(a, e, 0.0, 0.0, 0.5, 0.0, mu)
            sun = Body("Sun", GM_SUN, [0, 0, 0], [0, 0, 0])
            mer = Body("Mercury", GM["Mercury"], r, v)
            from orrery.bodies import recentre
            recentre([sun, mer])
            sim = Simulation([sun, mer], 0.5, "yoshida6", relativity=rel)
            sim.run(41 * per)
            rr, vv = rel_state(sun, mer)
            el = kepler.state_to_elements(rr, vv, mu)
            return el["node"] + el["argp"]

        theory = 6 * math.pi * GM_SUN / (C_AU_PER_DAY ** 2 * a * (1 - e * e))
        advance = perihelion(True) - perihelion(False)
        self.assertAlmostEqual(advance / (41 * theory), 1.0, delta=1e-3)
        per_century = math.degrees(advance) * 3600 / 41 * 36525 / per
        self.assertAlmostEqual(per_century, 42.98, delta=0.05)

    def test_off_by_default_and_speed_of_light(self):
        from orrery.integrate import C_AU_PER_DAY
        self.assertAlmostEqual(C_AU_PER_DAY, 173.1446, places=4)
        bodies, _mu, _r, _v = two_body()
        self.assertFalse(Simulation(bodies, 1.0).relativity)


def rel_state(sun, body):
    return ([body.pos[i] - sun.pos[i] for i in range(3)],
            [body.vel[i] - sun.vel[i] for i in range(3)])


class TestWatch(unittest.TestCase):
    def test_closest_approach_of_circular_pair(self):
        # Two test particles on the same circular orbit, half a turn apart,
        # stay one diameter apart; a third on a smaller orbit laps one.
        sun = Body("Sun", GM_SUN, [0, 0, 0], [0, 0, 0])
        v = math.sqrt(GM_SUN)
        a = Body("A", 0.0, [1, 0, 0], [0, v, 0])
        b = Body("B", 0.0, [-1, 0, 0], [0, -v, 0])
        c = Body("C", 0.0, [0, 0.8, 0], [-math.sqrt(GM_SUN / 0.8), 0, 0])
        sim = Simulation([sun, a, b, c], 0.5).watch("A", "B").watch("A", "C")
        sim.run(800.0)
        d, _t = sim.closest_approach("A", "B")
        self.assertAlmostEqual(d, 2.0, places=6)
        d, t = sim.closest_approach("A", "C")
        self.assertAlmostEqual(d, 0.2, delta=0.002)   # same longitude, r 1 vs 0.8
        self.assertGreater(t, 0.0)


class TestDegenerateSystems(unittest.TestCase):
    def test_energy_error_with_zero_starting_energy(self):
        # A star at rest plus test particles: E0 == 0 used to divide by zero
        # (scenarios.run records energy_error every frame).
        sun = Body("Sun", GM_SUN, [0, 0, 0], [0, 0, 0])
        probe = Body("Probe", 0.0, [1, 0, 0], [0, math.sqrt(GM_SUN), 0])
        sim = Simulation([sun, probe], 1.0)
        sim.run(30.0)
        self.assertEqual(sim.energy_error(), 0.0)
        self.assertEqual(sim.angular_momentum_error(), 0.0)

    def test_coincident_bodies_rejected(self):
        a = Body("A", GM_SUN, [1, 0, 0], [0, 0, 0])
        b = Body("B", 0.0, [1, 0, 0], [0, 0.01, 0])
        with self.assertRaises(ValueError) as ctx:
            Simulation([a, b], 1.0)
        self.assertIn("same position", str(ctx.exception))
        # Two test particles may share a position: neither exerts force.
        c = Body("C", 0.0, [1, 0, 0], [0, 0.02, 0])
        sun = Body("Sun", GM_SUN, [0, 0, 0], [0, 0, 0])
        Simulation([sun, b, c], 1.0).run(5.0)


class TestBurnValidation(unittest.TestCase):
    def pair(self):
        sun = Body("Sun", GM_SUN, [0, 0, 0], [0, 0, 0])
        probe = Body("Probe", 0.0, [1, 0, 0], [0, math.sqrt(GM_SUN), 0])
        return [sun, probe]

    def test_bad_burns_rejected_up_front(self):
        bad = [Burn(10.0, "Voyager", 0.001),        # unknown body
               Burn(10.0, 7, 0.001),                # index out of range
               Burn(-1.0, "Probe", 0.001),          # before the start
               Burn(10.0, "Probe", [0.001, 0.0], mode="vector"),
               Burn(10.0, "Probe", 0.001, mode="retro")]
        for burn in bad:
            with self.subTest(body=burn.body, t=burn.t, mode=burn.mode):
                with self.assertRaises(ValueError):
                    Simulation(self.pair(), 1.0, burns=[burn])

    def test_prograde_burn_at_rest_is_explained(self):
        with self.assertRaises(ValueError) as ctx:
            Simulation(self.pair(), 1.0, burns=[Burn(0.0, "Sun", 0.001)]).run(1.0)
        self.assertIn("mode='vector'", str(ctx.exception))

    def test_pending_burns_after_run(self):
        sim = Simulation(self.pair(), 1.0,
                         burns=[Burn(5.0, "Probe", 0.001),
                                Burn(50.0, "Probe", 0.001)])
        sim.run(10.0)
        self.assertEqual([b.t for b in sim.pending_burns()], [50.0])


if __name__ == "__main__":
    unittest.main()
