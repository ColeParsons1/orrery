import contextlib
import io
import json
import os
import re
import tempfile
import unittest

from orrery import cli, scenarios, viewer


class TestViewer(unittest.TestCase):
    def test_html_embeds_parseable_data(self):
        res = scenarios.run(scenarios.build("transfer"))
        html = viewer.render_html([res])
        self.assertTrue(html.startswith("<!DOCTYPE html>"))
        m = re.search(r"const RUNS = (\[.*?\]);\n", html, re.S)
        self.assertIsNotNone(m)
        data = json.loads(m.group(1).replace("<\\/", "</"))
        self.assertEqual(data[0]["name"], "transfer")
        self.assertNotIn("_sim", data[0])
        self.assertEqual(data[0]["units"], "au-day")
        for control in ('id="play"', 'id="speed"', 'id="trails"',
                        'id="zoom"', 'id="frame"', 'id="legend"',
                        'id="probe"', 'id="readout"'):
            self.assertIn(control, html)

    def test_figure8_marked_dimensionless(self):
        res = scenarios.run(scenarios.build("figure8", periods=0.2))
        self.assertEqual(res["units"], "dimensionless")
        self.assertIn('run.units === "dimensionless"', viewer.render_html([res]))


class TestCLI(unittest.TestCase):
    def _run(self, argv):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            code = cli.main(argv)
        self.assertEqual(code, 0)
        return buf.getvalue()

    def test_run_writes_viewer(self):
        out = os.path.join(tempfile.mkdtemp(), "orbit.html")
        text = self._run(["run", "--scenario", "transfer", "--out", out])
        self.assertIn("probe-Mars separation", text)
        self.assertTrue(os.path.getsize(out) > 10000)

    def test_run_with_overrides(self):
        out = os.path.join(tempfile.mkdtemp(), "orbit.html")
        text = self._run(["run", "--scenario", "inner", "--years", "0.5",
                          "--dt", "0.5", "--integrator", "leapfrog",
                          "--date", "2030-01-01", "--out", out])
        self.assertIn("0.5 yr", text)

    def test_hohmann_and_state(self):
        self.assertIn("2.945 km/s", self._run(["hohmann"]))
        text = self._run(["state", "--date", "2026-12-18"])
        self.assertIn("Neptune", text)
        self.assertIn("Moon is", text)

    def test_bad_numbers_rejected_with_usage_errors(self):
        for argv in (["run", "--dt", "-1"], ["run", "--dt", "0"],
                     ["run", "--years", "-2"], ["run", "--years", "nan"],
                     ["hohmann", "--r1", "0"], ["hohmann", "--r2", "-1.5"]):
            with self.subTest(argv=argv):
                err = io.StringIO()
                with self.assertRaises(SystemExit) as ctx:
                    with contextlib.redirect_stderr(err):
                        cli.main(argv)
                self.assertEqual(ctx.exception.code, 2)
                self.assertIn("positive", err.getvalue())

    def test_years_with_transfer_and_bad_out_path(self):
        with self.assertRaises(SystemExit) as ctx:
            cli.main(["run", "--scenario", "transfer", "--years", "5"])
        self.assertIn("does not apply", str(ctx.exception.code))
        with self.assertRaises(SystemExit) as ctx:
            with contextlib.redirect_stdout(io.StringIO()):
                cli.main(["run", "--scenario", "transfer",
                          "--out", "/nonexistent-dir/x.html"])
        self.assertIn("cannot write", str(ctx.exception.code))

    def test_figure8_ignores_day_sized_overrides_from_all(self):
        from orrery.cli import _kwargs, build_parser
        args = build_parser().parse_args(["run", "--dt", "2", "--years", "5"])
        self.assertEqual(_kwargs("figure8", args), {})
        args = build_parser().parse_args(["run", "--scenario", "figure8",
                                          "--dt", "0.001", "--years", "2"])
        self.assertEqual(_kwargs("figure8", args),
                         {"dt": 0.001, "periods": 2.0})
        text = self._run(["run", "--scenario", "figure8", "--years", "1",
                          "--out", os.path.join(tempfile.mkdtemp(), "f.html")])
        self.assertIn("1.0 T ", text)

    def test_csv_export_round_trips_states(self):
        import csv
        d = tempfile.mkdtemp()
        out, path = os.path.join(d, "o.html"), os.path.join(d, "t.csv")
        text = self._run(["run", "--scenario", "transfer", "--out", out,
                          "--csv", path])
        self.assertIn("(1364 rows)", text)      # 341 frames x 4 bodies
        with open(path, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual(len(rows), 1364)
        self.assertEqual({r["body"] for r in rows}, {"Sun", "Earth", "Mars", "Probe"})
        # The last probe row is the simulation's final state, exactly.
        res = scenarios.run(scenarios.build("transfer"))
        probe = res["_sim"].body("Probe")
        last = [r for r in rows if r["body"] == "Probe"][-1]
        self.assertEqual([float(last[k]) for k in ("x", "y", "z")], probe.pos)
        self.assertEqual([float(last[k]) for k in ("vx", "vy", "vz")], probe.vel)
        self.assertNotIn("_states", viewer.render_html([res]))

    def test_hohmann_between_named_planets(self):
        text = self._run(["hohmann", "--from", "Earth", "--to", "Mars"])
        self.assertIn("Earth (1.0000 AU) -> Mars (1.5237 AU)", text)
        # Earth-Mars synodic period is 780 days.
        self.assertRegex(text, r"every\s+779\.\d days")
        inward = self._run(["hohmann", "--from", "Earth", "--to", "Venus"])
        self.assertIn("departure burn            -", inward)  # slow down
        self.assertRegex(inward, r"every\s+583\.\d days")
        with self.assertRaises(SystemExit):
            cli.main(["hohmann", "--from", "Earth", "--r1", "2"])
        with self.assertRaises(SystemExit):
            cli.main(["hohmann", "--from", "Mars", "--to", "Mars"])

    def test_record_every_controls_frame_count(self):
        out = os.path.join(tempfile.mkdtemp(), "o.html")
        text = self._run(["run", "--scenario", "transfer", "--record-every",
                          "10", "--out", out])
        self.assertIn(" 69 frames", text)      # 678.9 days / 10, + start, end
        for bad in (["--record-every", "0.1"], ["--record-every", "0.001",
                                                 "--dt", "0.001"]):
            with self.assertRaises(SystemExit) as ctx:
                with contextlib.redirect_stdout(io.StringIO()):
                    cli.main(["run", "--scenario", "transfer", "--out",
                              os.devnull] + bad)
            self.assertIsInstance(ctx.exception.code, str)

    def test_elements_command(self):
        text = self._run(["elements", "--years", "0"])
        rows = {l.split()[0]: l.split() for l in text.splitlines()[2:]}
        self.assertEqual(len(rows), 8)
        for name, cols in rows.items():
            # At the start the osculating elements are the mean elements.
            self.assertEqual(cols[1], cols[2], name)
            self.assertEqual(cols[3], cols[4], name)
        text = self._run(["elements", "--years", "20"])
        rows = {l.split()[0]: l.split() for l in text.splitlines()[2:]}
        # Mercury's perihelion longitude stays near 77.5 deg (no numerical
        # precession), while Jupiter's pull moves Saturn's osculating
        # eccentricity well away from its mean value (0.0522 vs 0.0536).
        self.assertAlmostEqual(float(rows["Mercury"][6]), 77.5, delta=0.3)
        self.assertGreater(abs(float(rows["Saturn"][3]) - float(rows["Saturn"][4])), 0.001)
        with self.assertRaises(SystemExit):
            cli.main(["elements", "--years", "-1"])

    def test_state_warns_outside_fit_range(self):
        self.assertIn("fitted for 1800-2050",
                      self._run(["state", "--date", "1700-01-01"]))
        self.assertNotIn("fitted", self._run(["state", "--date", "2026-12-18"]))


if __name__ == "__main__":
    unittest.main()
