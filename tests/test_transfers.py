import contextlib
import io
import math
import os
import tempfile
import unittest
import xml.etree.ElementTree as ET
from datetime import datetime

from orrery import bodies as B
from orrery import cli, kepler, transfers


class TestPorkchop(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.grid = transfers.porkchop("Earth", "Mars", datetime(2026, 8, 1),
                                      240, 120, 420, step_days=8)

    def test_2026_mars_window(self):
        # The 2026 Earth-Mars opportunity opens in late 2026; the cheapest
        # launch energy is close to the ideal circular Hohmann value
        # (2.945 km/s -> C3 8.7 km^2/s^2).
        c = transfers.best(self.grid)
        self.assertTrue(datetime(2026, 10, 1) <= c["depart"] <= datetime(2026, 12, 15),
                        c["depart"])
        self.assertTrue(7.0 < c["c3"] < 14.0, c["c3"])
        self.assertTrue(150 <= c["tof"] <= 360)

    def test_best_transfer_really_reaches_mars(self):
        c = transfers.best(self.grid)
        r1, vp1 = B.planet_heliocentric("Earth", c["depart"])
        r2, _ = B.planet_heliocentric("Mars", c["arrive"])
        v1, _ = kepler.lambert(r1, r2, c["tof"], B.GM_SUN)
        end, _ = kepler.propagate(r1, v1, B.GM_SUN, c["tof"])
        self.assertLess(math.dist(end, r2), 1e-8)
        vinf = math.dist(v1, vp1) * transfers.KMS
        self.assertAlmostEqual(vinf ** 2, c["c3"], places=9)

    def test_off_window_is_expensive(self):
        # Half a synodic period later (mid-2027) no cheap transfer exists.
        late = transfers.porkchop("Earth", "Mars", datetime(2027, 9, 1), 60,
                                  120, 420, step_days=15)
        self.assertGreater(transfers.best(late)["c3"],
                           2.0 * transfers.best(self.grid)["c3"])

    def test_svg_and_validation(self):
        svg = transfers.porkchop_svg(self.grid)
        root = ET.fromstring(svg)
        self.assertEqual(root.tag, "{http://www.w3.org/2000/svg}svg")
        self.assertGreater(svg.count("<rect"), 100)
        with self.assertRaises(ValueError):
            transfers.porkchop("Earth", "Earth", datetime(2026, 1, 1), 10, 100, 200)
        with self.assertRaises(ValueError):
            transfers.porkchop("Earth", "Pluto", datetime(2026, 1, 1), 10, 100, 200)
        with self.assertRaises(ValueError):
            transfers.porkchop("Earth", "Mars", datetime(2026, 1, 1), 10, 300, 200)

    def test_window_command(self):
        out = os.path.join(tempfile.mkdtemp(), "p.svg")
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            cli.main(["window", "--days", "120", "--start", "2026-09-01",
                      "--step", "10", "--svg", out])
        text = buf.getvalue()
        self.assertIn("Earth -> Mars", text)
        self.assertIn("lowest launch energy", text)
        self.assertTrue(os.path.getsize(out) > 1000)
        with self.assertRaises(SystemExit):
            cli.main(["window", "--from", "Mars", "--to", "Mars"])


if __name__ == "__main__":
    unittest.main()
