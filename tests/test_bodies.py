import math
import unittest
from datetime import datetime, timedelta, timezone

from orrery import bodies as B


def norm(v):
    return math.sqrt(sum(c * c for c in v))


class TestConstants(unittest.TestCase):
    def test_gm_values(self):
        # GM_sun = k^2 and Jupiter is ~1/1047 of the Sun.
        self.assertAlmostEqual(B.GM_SUN, 2.9591220828559e-4, places=15)
        self.assertAlmostEqual(B.GM_SUN / B.GM["Jupiter"], 1047.3486, places=3)
        self.assertAlmostEqual(B.GM["Earth"] / B.GM["Moon"], 81.30056, places=4)

    def test_julian_date(self):
        self.assertEqual(B.julian_date(datetime(2000, 1, 1, 12)), 2451545.0)
        aware = datetime(2000, 1, 1, 7, tzinfo=timezone(timedelta(hours=-5)))
        self.assertEqual(B.julian_date(aware), 2451545.0)


class TestEphemeris(unittest.TestCase):
    def test_earth_perihelion_and_aphelion_2026(self):
        r_peri = norm(B.planet_heliocentric("Earth", datetime(2026, 1, 3))[0])
        r_aph = norm(B.planet_heliocentric("Earth", datetime(2026, 7, 6))[0])
        self.assertAlmostEqual(r_peri, 0.9833, delta=0.0005)
        self.assertAlmostEqual(r_aph, 1.0167, delta=0.0005)

    def test_planet_distances_and_speeds(self):
        when = datetime(2026, 12, 18)
        for name, a in (("Mercury", 0.387), ("Venus", 0.723), ("Mars", 1.524),
                        ("Jupiter", 5.203), ("Saturn", 9.537),
                        ("Uranus", 19.19), ("Neptune", 30.07)):
            pos, vel = B.planet_heliocentric(name, when)
            r = norm(pos)
            self.assertTrue(0.75 * a < r < 1.25 * a, (name, r))
            # vis-viva consistency with the element set
            v = norm(vel)
            self.assertAlmostEqual(
                v * v, B.GM_SUN * (2.0 / r - 1.0 / a), delta=0.02 * v * v)

    def test_jupiter_opposition_2026(self):
        # At opposition (2026-01-10) Earth and Jupiter share a heliocentric
        # ecliptic longitude.
        when = datetime(2026, 1, 10)
        e = B.planet_heliocentric("Earth", when)[0]
        j = B.planet_heliocentric("Jupiter", when)[0]
        d = math.degrees(math.atan2(e[1], e[0]) - math.atan2(j[1], j[0]))
        self.assertLess(abs((d + 180.0) % 360.0 - 180.0), 1.5)

    def test_moon_distance_range(self):
        for day in range(0, 60, 3):
            r, _ = B.moon_geocentric(datetime(2026, 12, 1) + timedelta(days=day))
            km = norm(r) * B.AU_KM
            self.assertTrue(356000 < km < 407000, km)


class TestSolarSystem(unittest.TestCase):
    def test_barycentric_start_has_zero_momentum(self):
        bodies = B.solar_system(datetime(2026, 12, 18))
        self.assertEqual([b.name for b in bodies], list(B.BODIES))
        p = [sum(b.gm * b.vel[i] for b in bodies) for i in range(3)]
        self.assertLess(norm(p), 1e-18)
        total = sum(b.gm for b in bodies)
        com = [sum(b.gm * b.pos[i] for b in bodies) / total for i in range(3)]
        self.assertLess(norm(com), 1e-15)

    def test_earth_moon_split_preserves_barycentre(self):
        when = datetime(2026, 12, 18)
        emb, _ = B.planet_heliocentric("Earth", when)
        bodies = {b.name: b for b in B.solar_system(when, ("Sun", "Earth", "Moon"),
                                                     barycentric=False)}
        e, m = bodies["Earth"], bodies["Moon"]
        bary = [(e.gm * e.pos[i] + m.gm * m.pos[i]) / (e.gm + m.gm)
                for i in range(3)]
        for a, b in zip(bary, emb):
            self.assertAlmostEqual(a, b, places=12)

    def test_earth_without_moon_carries_its_mass(self):
        bodies = B.solar_system(datetime(2026, 12, 18), ("Sun", "Earth"))
        self.assertAlmostEqual(bodies[1].gm, B.GM["Earth"] + B.GM["Moon"],
                               places=20)

    def test_unknown_body(self):
        with self.assertRaises(ValueError):
            B.solar_system(datetime(2026, 1, 1), ("Sun", "Vulcan"))


if __name__ == "__main__":
    unittest.main()
