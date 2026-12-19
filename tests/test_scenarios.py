import math
import unittest

from orrery import kepler, scenarios
from orrery.bodies import GM_SUN


def angle_from_jupiter(sim, name):
    sun, jup, p = sim.body("Sun").pos, sim.body("Jupiter").pos, sim.body(name).pos
    aj = math.atan2(jup[1] - sun[1], jup[0] - sun[0])
    ap = math.atan2(p[1] - sun[1], p[0] - sun[0])
    return math.degrees((ap - aj + math.pi) % (2 * math.pi) - math.pi)


class TestTransfer(unittest.TestCase):
    def test_probe_meets_mars_and_circularises(self):
        sc = scenarios.build("transfer")
        sim = sc.simulation()
        t_arr = sc.notes["t_transfer_days"]
        sim.run(t_arr)
        probe, mars = sim.body("Probe"), sim.body("Mars")
        self.assertAlmostEqual(sim.t, t_arr, places=6)
        self.assertLess(math.dist(probe.pos, mars.pos), 0.002)   # < 300,000 km
        # both burns fired exactly at their epochs
        self.assertEqual([b.applied_at for b in sim.burns], [0.0, t_arr])
        el = kepler.state_to_elements(probe.pos, probe.vel, GM_SUN)
        self.assertLess(el["e"], 1e-3)
        self.assertAlmostEqual(el["a"], 1.523679, delta=1e-3)
        sim.run(sc.duration - sim.t)
        self.assertLess(math.dist(probe.pos, mars.pos), 0.002)

    def test_transfer_orbit_apsides(self):
        sc = scenarios.build("transfer")
        sim = sc.simulation()
        sim.run(10.0)
        p = sim.body("Probe")
        el = kepler.state_to_elements(p.pos, p.vel, GM_SUN)
        self.assertAlmostEqual(el["a"] * (1 - el["e"]), 1.0, delta=1e-4)
        self.assertAlmostEqual(el["a"] * (1 + el["e"]), 1.523679, delta=1e-4)


class TestLagrange(unittest.TestCase):
    def test_trojans_stay_put_and_librate(self):
        sc = scenarios.build("lagrange", years=200.0)
        sim = sc.simulation()
        ranges = {n: [999.0, -999.0] for n in ("L4", "L5", "Tadpole")}

        def cb(s):
            for n, rg in ranges.items():
                a = angle_from_jupiter(s, n)
                rg[0], rg[1] = min(rg[0], a), max(rg[1], a)

        sim.run(sc.duration, record_every=50.0, callback=cb)
        self.assertAlmostEqual(ranges["L4"][0], 60.0, delta=0.05)
        self.assertAlmostEqual(ranges["L4"][1], 60.0, delta=0.05)
        self.assertAlmostEqual(ranges["L5"][0], -60.0, delta=0.05)
        lo, hi = ranges["Tadpole"]
        self.assertGreater(lo, 20.0)      # librates about L4 ...
        self.assertLess(hi, 110.0)        # ... without escaping
        self.assertGreater(hi - lo, 20.0)  # and really does move

    def test_tadpole_period_and_horseshoe(self):
        # The particle displaced from L5 was labelled a "large tadpole",
        # but it does not stay on one side: it is a horseshoe orbit that
        # passes behind the Sun (180 deg from Jupiter) yet never gets
        # close to Jupiter.  The L4 tadpole's libration period is near the
        # linear theory T_J / sqrt(27 mu / 4), lengthened a few per cent
        # by its +-27 deg amplitude.
        sc = scenarios.build("lagrange", years=480.0)
        sim = sc.simulation()
        ts, tad, horse = [], [], []

        def cb(s):
            ts.append(s.t / 365.25)
            tad.append(angle_from_jupiter(s, "Tadpole") % 360.0)
            horse.append(angle_from_jupiter(s, "Horseshoe") % 360.0)

        sim.run(sc.duration, record_every=10.0, callback=cb)
        self.assertGreater(max(horse), 300.0)       # starts on the L5 side ...
        self.assertLess(min(horse), 150.0)          # ... crosses to L4's
        self.assertTrue(any(170 < a < 190 for a in horse))  # via L3
        self.assertGreater(min(horse), 10.0)        # never meets Jupiter
        # Average out Jupiter's 11.9-year epicycles, then time the maxima.
        w = int(11.86 * 365.25 / 10.0)
        sm = [sum(tad[i:i + w]) / w for i in range(len(tad) - w)]
        peaks = [ts[i + w // 2] for i in range(1, len(sm) - 1)
                 if sm[i] > sm[i - 1] and sm[i] >= sm[i + 1]]
        self.assertGreaterEqual(len(peaks), 2)
        period = (peaks[-1] - peaks[0]) / (len(peaks) - 1)
        theory = sc.notes["libration_years"]
        self.assertGreater(period, theory)
        self.assertLess(period / theory, 1.06)


class TestRunRecorder(unittest.TestCase):
    def test_inner_run_energy_and_frames(self):
        res = scenarios.run(scenarios.build("inner", years=1.0))
        self.assertEqual(len(res["frames"]), len(res["times"]))
        self.assertEqual(len(res["frames"][0]), 2 * len(res["bodies"]))
        self.assertLess(max(abs(e) for e in res["energy"]), 1e-6)
        self.assertAlmostEqual(res["times"][-1], 365.25, places=3)

    def test_deterministic(self):
        a = scenarios.run(scenarios.build("transfer"))
        b = scenarios.run(scenarios.build("transfer"))
        self.assertEqual(a["frames"], b["frames"])
        self.assertEqual(a["energy"], b["energy"])

    def test_unknown_scenario(self):
        with self.assertRaises(ValueError):
            scenarios.build("warp")


class TestSolar(unittest.TestCase):
    def test_mercury_perihelion_does_not_drift_numerically(self):
        # With the 4th-order integrator at the scenario's 2-day step,
        # Mercury's perihelion precessed ~0.6 deg/yr purely from step
        # error (15 deg in 20 years); the real rate is 0.0016 deg/yr.
        from orrery import bodies
        sc = scenarios.build("solar", years=20.0)
        self.assertEqual(sc.integrator, "yoshida6")
        sim = sc.simulation()
        sim.run(sc.duration)
        sun, mer = sim.body("Sun"), sim.body("Mercury")
        r = [mer.pos[i] - sun.pos[i] for i in range(3)]
        v = [mer.vel[i] - sun.vel[i] for i in range(3)]
        el = kepler.state_to_elements(r, v, GM_SUN + mer.gm)
        varpi = math.degrees(el["node"] + el["argp"]) % 360.0
        start = kepler.state_to_elements(
            *bodies.planet_heliocentric("Mercury", scenarios.DEFAULT_DATE),
            GM_SUN + mer.gm)
        varpi0 = math.degrees(start["node"] + start["argp"]) % 360.0
        self.assertLess(abs(varpi - varpi0), 0.2)


class TestHalley(unittest.TestCase):
    def test_integrating_back_from_2061_finds_the_1986_perihelion(self):
        # Start at the 2061 perihelion, reverse time and integrate with
        # all eight planets: the comet must pass perihelion again within a
        # few days of 1986-02-09 at q ~ 0.587 AU, despite the run ignoring
        # Halley's non-gravitational (outgassing) forces.
        from datetime import datetime, timedelta
        sim = scenarios.build("halley").simulation().reverse()
        sun, comet = sim.body("Sun"), sim.body("Halley")
        sim.run(72 * 365.25)
        best_d, best_t = 99.0, None
        while sim.t < 78 * 365.25:
            sim.step()
            d = math.dist(comet.pos, sun.pos)
            if d < best_d:
                best_d, best_t = d, sim.t
        when = scenarios.HALLEY_PERIHELION - timedelta(days=best_t)
        self.assertLess(abs((when - datetime(1986, 2, 9)).days), 5, when)
        self.assertAlmostEqual(best_d, 0.587, delta=0.005)

    def test_2061_close_approaches(self):
        # Published (JPL via Wikipedia): Earth approach one day after the
        # 2061-07-28 perihelion; Venus passes within 0.0543 AU on 2061-08-20.
        from datetime import timedelta
        sc = scenarios.build("halley", years=0.3, dt=0.25)
        sim = sc.simulation()
        sim.run(sc.duration)
        d, t = sim.closest_approach("Halley", "Venus")
        self.assertAlmostEqual(d, 0.0543, delta=0.0005)
        when = scenarios.HALLEY_PERIHELION + timedelta(days=t)
        self.assertEqual(when.strftime("%Y-%m-%d"), "2061-08-20")
        _d, t = sim.closest_approach("Halley", "Earth")
        when = scenarios.HALLEY_PERIHELION + timedelta(days=t)
        self.assertEqual(when.strftime("%Y-%m-%d"), "2061-07-29")

    def test_reverse_retraces_a_run(self):
        sim = scenarios.build("figure8").simulation()
        start = [list(b.pos) for b in sim.bodies]
        sim.run(2.0)
        sim.reverse().run(2.0)
        for b, p0 in zip(sim.bodies, start):
            self.assertLess(math.dist(b.pos, p0), 1e-12)


class TestFigureEight(unittest.TestCase):
    def test_returns_to_start_after_one_period(self):
        sim = scenarios.build("figure8").simulation()
        start = [list(b.pos) for b in sim.bodies]
        sim.run(scenarios.FIGURE8_PERIOD)
        for b, p0 in zip(sim.bodies, start):
            self.assertLess(math.dist(b.pos, p0), 1e-6, b.name)
        self.assertLess(abs(sim.energy_error()), 1e-12)

    def test_choreography_bodies_swap_places_every_third(self):
        sim = scenarios.build("figure8").simulation()
        start = [list(b.pos) for b in sim.bodies]
        sim.run(scenarios.FIGURE8_PERIOD / 3.0)
        # A takes C's starting place, B takes A's, C takes B's.
        for k, target in ((0, 2), (1, 0), (2, 1)):
            self.assertLess(math.dist(sim.bodies[k].pos, start[target]), 1e-6)

    def test_zero_total_momentum(self):
        sc = scenarios.build("figure8")
        for i in range(3):
            self.assertAlmostEqual(sum(b.gm * b.vel[i] for b in sc.bodies),
                                   0.0, places=12)


class TestMars2026(unittest.TestCase):
    def test_lambert_arc_meets_mars_in_the_n_body_run(self):
        sc = scenarios.build("mars2026")
        self.assertAlmostEqual(sc.notes["c3"], 9.17, delta=0.05)
        sim = sc.simulation()
        sim.run(sc.notes["tof_days"])
        probe, mars = sim.body("Probe"), sim.body("Mars")
        # Mars is integrated with mutual gravity, so it drifts slightly from
        # the Kepler ellipse the Lambert solve aimed at: < 50,000 km.
        self.assertLess(math.dist(probe.pos, mars.pos) * 149597870.7, 50000.0)
        self.assertEqual(sim.burns[0].applied_at, sc.notes["tof_days"])
        rel_v = math.dist(probe.vel, mars.vel) * 149597870.7 / 86400.0
        self.assertLess(rel_v, 0.05)    # matched to Mars within 50 m/s
        sim.run(sc.duration - sim.t)
        self.assertLess(math.dist(probe.pos, mars.pos) * 149597870.7, 50000.0)

    def test_other_departure_date(self):
        from datetime import datetime
        sc = scenarios.build("mars2026", depart=datetime(2026, 11, 20), tof=280.0)
        self.assertIn("2026-11-20", sc.description)


class TestRepeatRuns(unittest.TestCase):
    def test_running_a_scenario_twice_gives_identical_results(self):
        # Simulation used to integrate the scenario's own Body objects and
        # Burn records, so a second run started from the first run's end
        # state with both burns already marked as done.
        sc = scenarios.build("transfer")
        start = [list(b.pos) for b in sc.bodies]
        first = scenarios.run(sc)
        self.assertEqual([list(b.pos) for b in sc.bodies], start)
        self.assertTrue(all(bn.applied_at is None for bn in sc.burns))
        second = scenarios.run(sc)
        self.assertEqual(first["frames"], second["frames"])
        self.assertEqual([bn.applied_at for bn in second["_sim"].burns],
                         [bn.applied_at for bn in first["_sim"].burns])


if __name__ == "__main__":
    unittest.main()
