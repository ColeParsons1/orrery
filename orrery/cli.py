"""Command-line interface: ``python3 -m orrery <command>``.

Commands
--------
list                         describe the built-in scenarios
run --scenario NAME|all      integrate and write the HTML viewer
state --date YYYY-MM-DD      print heliocentric planet positions
hohmann --r1 1 --r2 1.524    print an impulsive transfer budget
window --from Earth --to Mars search launch windows (porkchop plot)
elements --years 50           osculating elements after an N-body run
"""

import argparse
import math
import sys
import time
from datetime import datetime, timedelta

from . import bodies as B
from . import kepler, scenarios, transfers, viewer
from .integrate import Simulation

KMS = B.AU_KM / 86400.0   # AU/day -> km/s


def _date(text):
    for fmt in ("%Y-%m-%d", "%Y-%m-%d %H:%M", "%Y-%m-%dT%H:%M"):
        try:
            return datetime.strptime(text, fmt)
        except ValueError:
            pass
    raise argparse.ArgumentTypeError("bad date %r (use YYYY-MM-DD)" % text)


def _positive(text):
    """argparse type: a finite number greater than zero."""
    try:
        value = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError("%r is not a number" % text)
    if not (math.isfinite(value) and value > 0.0):
        raise argparse.ArgumentTypeError("must be a positive number (got %s)" % text)
    return value


def build_parser():
    p = argparse.ArgumentParser(
        prog="orrery",
        description="N-body orbital mechanics sandbox with HTML playback.")
    sub = p.add_subparsers(dest="cmd", required=True)

    sub.add_parser("list", help="list built-in scenarios")

    r = sub.add_parser("run", help="integrate scenario(s), write orbit.html")
    r.add_argument("--scenario", default="all",
                   choices=sorted(scenarios.SCENARIOS) + ["all"])
    r.add_argument("--date", type=_date, default=scenarios.DEFAULT_DATE,
                   help="start date for inner/solar, or the departure date "
                        "for mars2026 (default 2026-12-18 / 2026-11-01)")
    r.add_argument("--years", type=_positive, default=None,
                   help="override the scenario duration (not for transfer "
                        "or mars2026, whose length follows from the transfer "
                        "orbit; for figure8 it counts orbital periods)")
    r.add_argument("--dt", type=_positive, default=None,
                   help="override the step size in days")
    r.add_argument("--integrator", choices=("yoshida", "yoshida6", "leapfrog"),
                   default=None,
                   help="override the scenario's integrator (yoshida6 for "
                        "solar and halley, yoshida otherwise)")
    r.add_argument("--record-every", type=_positive, default=None,
                   metavar="DAYS",
                   help="record a viewer frame every DAYS of simulated time "
                        "(default: per scenario; smaller = smoother playback "
                        "and a bigger file)")
    r.add_argument("--relativity", action="store_true",
                   help="add the 1PN general-relativity correction from the "
                        "Sun (Mercury's perihelion advance)")
    r.add_argument("--csv", default=None, metavar="FILE",
                   help="also write every recorded state (positions and "
                        "velocities at full precision) as CSV")
    r.add_argument("--out", default="orbit.html")

    s = sub.add_parser("state", help="planet positions on a date")
    s.add_argument("--date", type=_date, default=scenarios.DEFAULT_DATE)

    h = sub.add_parser("hohmann", help="Hohmann transfer between circular "
                                       "heliocentric orbits")
    h.add_argument("--r1", type=_positive, default=None,
                   help="departure orbit radius, AU (default 1.0)")
    h.add_argument("--r2", type=_positive, default=None,
                   help="target orbit radius, AU (default 1.523679)")
    h.add_argument("--from", dest="origin", choices=B.PLANETS, default=None,
                   help="use this planet's mean distance (J2000 semi-major "
                        "axis) as r1")
    h.add_argument("--to", dest="target", choices=B.PLANETS, default=None,
                   help="use this planet's mean distance as r2")

    el = sub.add_parser("elements", help="osculating orbital elements after "
                                         "an N-body run vs the mean elements")
    el.add_argument("--date", type=_date, default=scenarios.DEFAULT_DATE)
    el.add_argument("--years", type=float, default=50.0,
                    help="years to integrate the Sun and eight planets "
                         "(0 = just convert the starting states)")
    el.add_argument("--dt", type=_positive, default=2.0)
    el.add_argument("--integrator", choices=("yoshida", "yoshida6", "leapfrog"),
                    default="yoshida6")

    w = sub.add_parser("window", help="launch-window (porkchop) search "
                                      "between two planets")
    w.add_argument("--from", dest="origin", default="Earth",
                   choices=B.PLANETS)
    w.add_argument("--to", dest="target", default="Mars", choices=B.PLANETS)
    w.add_argument("--start", type=_date, default=datetime(2026, 8, 1),
                   help="first departure date (default 2026-08-01)")
    w.add_argument("--days", type=_positive, default=240.0,
                   help="span of departure dates to scan")
    w.add_argument("--tof", type=_positive, nargs=2, default=(120.0, 420.0),
                   metavar=("MIN", "MAX"), help="time-of-flight range, days")
    w.add_argument("--step", type=_positive, default=4.0,
                   help="grid step in days")
    w.add_argument("--svg", default=None, help="write a porkchop plot here")
    return p


_FIXED_LENGTH = ("transfer", "mars2026")


def _kwargs(name, args):
    kw = {}
    if args.integrator is not None:
        kw["integrator"] = args.integrator
    if args.dt is not None:
        kw["dt"] = args.dt
    if name in ("inner", "solar"):
        kw["date"] = args.date
    if name == "mars2026" and args.date != scenarios.DEFAULT_DATE:
        kw["depart"] = args.date
    if name == "figure8":
        # Dimensionless units: day-sized overrides meant for the solar
        # system runs of "--scenario all" must not leak in.
        kw.pop("dt", None)
        if args.scenario == "figure8":
            if args.dt is not None:
                kw["dt"] = args.dt
            if args.years is not None:
                kw["periods"] = args.years   # --years counts periods here
        return kw
    if args.years is not None and name not in _FIXED_LENGTH:
        kw["years"] = args.years
    return kw


def cmd_run(args):
    names = (["inner", "solar", "lagrange", "transfer", "mars2026", "halley",
              "figure8"]
             if args.scenario == "all" else [args.scenario])
    if args.scenario in _FIXED_LENGTH and args.years is not None:
        raise SystemExit("--years does not apply to the %s scenario "
                         "(its length is set by the transfer orbit)"
                         % args.scenario)
    runs = []
    for name in names:
        sc = scenarios.build(name, **_kwargs(name, args))
        sc.relativity = args.relativity
        if args.record_every is not None:
            if args.record_every < sc.dt and args.scenario != "all":
                raise SystemExit("--record-every %g is shorter than the step "
                                 "(%g); frames can only be recorded between "
                                 "steps" % (args.record_every, sc.dt))
            frames = sc.duration / args.record_every
            if frames > 20000:
                raise SystemExit("--record-every %g gives %d frames for %s; "
                                 "keep it under 20000" % (args.record_every,
                                                          frames, name))
            sc.record_every = max(args.record_every, sc.dt)
        t0 = time.time()
        res = scenarios.run(sc)
        st = res["stats"]
        span = (st["days"] / sc.notes["period"] if name == "figure8"
                else st["days"] / 365.25)
        print("%-9s %-32s %6d steps  %7.1f %s  dE/E %+.2e  "
              "dL/L %.1e  %d frames  %.1fs"
              % (name, sc.title, st["steps"], span,
                 "T " if name == "figure8" else "yr",
                 st["energy_drift"], st["angular_momentum_drift"],
                 len(res["frames"]), time.time() - t0))
        for c in st["closest"]:
            when = ("day %.1f" % c["t"]) if not sc.notes.get("start") else (
                datetime.fromisoformat(sc.notes["start"])
                + timedelta(days=c["t"])).strftime("%Y-%m-%d %H:%M")
            dist = ("%.4f AU" % c["au"] if c["au"] >= 0.01
                    else "%.0f km" % (c["au"] * B.AU_KM))
            print("          closest %s-%s: %s at %s (sampled every step)"
                  % (c["a"], c["b"], dist, when))
        if name == "mars2026":
            sim = res["_sim"]
            n = res["notes"]
            print("          C3 %.2f km2/s2, %.0f-day coast, arrival burn %.2f "
                  "km/s, probe-Mars separation at end %.0f km"
                  % (n["c3"], n["tof_days"], n["dv2_kms"],
                     math.dist(sim.body("Probe").pos, sim.body("Mars").pos)
                     * B.AU_KM))
        if name == "transfer":
            sim = res["_sim"]
            miss = math.dist(sim.body("Probe").pos, sim.body("Mars").pos)
            n = res["notes"]
            print("          burns %.3f + %.3f km/s, %.1f-day coast, "
                  "probe-Mars separation at end %.0f km"
                  % (n["dv1_kms"], n["dv2_kms"], n["t_transfer_days"],
                     miss * B.AU_KM))
        runs.append(res)
    try:
        size = viewer.write_html(args.out, runs)
    except OSError as exc:
        raise SystemExit("cannot write %s: %s" % (args.out, exc.strerror))
    print("wrote %s (%.0f KB)" % (args.out, size / 1024.0))
    if args.csv:
        try:
            rows = scenarios.write_csv(args.csv, runs)
        except OSError as exc:
            raise SystemExit("cannot write %s: %s" % (args.csv, exc.strerror))
        print("wrote %s (%d rows)" % (args.csv, rows))
    return 0


def cmd_list(_args):
    for name in sorted(scenarios.SCENARIOS):
        sc = scenarios.build(name)
        print("%-9s %s\n          %s\n" % (name, sc.title, sc.description))
    return 0


def cmd_state(args):
    print("Heliocentric ecliptic J2000 positions on %s" % args.date.date())
    if not 1800 <= args.date.year <= 2050:
        print("note: the embedded elements are fitted for 1800-2050; "
              "expect larger errors in %d" % args.date.year)
    print("%-8s %10s %10s %10s %9s %8s"
          % ("body", "x AU", "y AU", "z AU", "r AU", "lon deg"))
    for name in B.PLANETS:
        pos, _vel = B.planet_heliocentric(name, args.date)
        r = math.sqrt(sum(c * c for c in pos))
        lon = math.degrees(math.atan2(pos[1], pos[0])) % 360.0
        print("%-8s %10.5f %10.5f %10.5f %9.5f %8.2f"
              % (name, pos[0], pos[1], pos[2], r, lon))
    mr, _ = B.moon_geocentric(args.date)
    print("Moon is %.0f km from Earth"
          % (math.sqrt(sum(c * c for c in mr)) * B.AU_KM))
    return 0


def cmd_hohmann(args):
    if args.origin and args.r1 is not None or args.target and args.r2 is not None:
        raise SystemExit("give either a planet (--from/--to) or a radius "
                         "(--r1/--r2) for each end, not both")
    r1 = B.semi_major_axis(args.origin) if args.origin else (args.r1 or 1.0)
    r2 = B.semi_major_axis(args.target) if args.target else (args.r2 or 1.523679)
    if r1 == r2:
        raise SystemExit("departure and target orbits are the same")
    h = kepler.hohmann(r1, r2, B.GM_SUN)
    label = lambda name, r: ("%s (%.4f AU)" % (name, r)) if name else "%.4f AU" % r
    print("Hohmann transfer %s -> %s" % (label(args.origin, r1),
                                         label(args.target, r2)))
    print("  transfer semi-major axis  %.4f AU" % h["a_transfer"])
    print("  departure burn            %+.3f km/s" % (h["dv1"] * KMS))
    print("  arrival burn              %+.3f km/s" % (h["dv2"] * KMS))
    print("  total delta-v             %.3f km/s"
          % ((abs(h["dv1"]) + abs(h["dv2"])) * KMS))
    print("  coast time                %.1f days" % h["t_transfer"])
    print("  target lead at launch     %.1f deg" % math.degrees(h["phase"]))
    p1, p2 = kepler.period(r1, B.GM_SUN), kepler.period(r2, B.GM_SUN)
    print("  launch windows every      %.1f days (synodic period)"
          % (1.0 / abs(1.0 / p1 - 1.0 / p2)))
    return 0


def cmd_elements(args):
    if not (math.isfinite(args.years) and 0.0 <= args.years <= 1000.0):
        raise SystemExit("--years must be between 0 and 1000")
    system = B.solar_system(args.date, ("Sun",) + B.PLANETS)
    sim = Simulation(system, args.dt, args.integrator)
    sim.run(args.years * 365.25)
    end = args.date + timedelta(days=args.years * 365.25)
    print("Osculating heliocentric elements on %s after %g years of N-body "
          "integration from %s" % (end.date(), args.years, args.date.date()))
    print("%-8s %10s %10s %9s   %10s %9s %8s"
          % ("body", "a AU", "mean a", "e", "mean e", "i deg", "lon peri"))
    sun = sim.body("Sun")
    for name in B.PLANETS:
        b = sim.body(name)
        r = [b.pos[i] - sun.pos[i] for i in range(3)]
        v = [b.vel[i] - sun.vel[i] for i in range(3)]
        osc = kepler.state_to_elements(r, v, B.GM_SUN + b.gm)
        mean = kepler.state_to_elements(*B.planet_heliocentric(name, end),
                                        B.GM_SUN + b.gm)
        print("%-8s %10.6f %10.6f %9.6f   %10.6f %9.4f %8.2f"
              % (name, osc["a"], mean["a"], osc["e"], mean["e"],
                 math.degrees(osc["inc"]),
                 math.degrees(osc["node"] + osc["argp"]) % 360.0))
    return 0


def cmd_window(args):
    if args.origin == args.target:
        raise SystemExit("--from and --to must be different planets")
    lo, hi = sorted(args.tof)
    grid = transfers.porkchop(args.origin, args.target, args.start, args.days,
                              lo, hi, step_days=args.step)
    n = sum(c is not None for row in grid["cells"] for c in row)
    print("%s -> %s: %d departures x %d flight times (%d transfers)"
          % (args.origin, args.target, len(grid["departs"]), len(grid["tofs"]), n))
    for label, key in (("lowest launch energy", "c3"),
                       ("lowest total v-infinity", "total")):
        c = transfers.best(grid, key)
        if c is None:
            print("no transfers found")
            return 0
        print("  %-24s depart %s  arrive %s  (%3.0f d)  C3 %6.2f km2/s2  "
              "v-inf dep %.2f / arr %.2f km/s"
              % (label, c["depart"].date(), c["arrive"].date(), c["tof"],
                 c["c3"], c["vinf_dep"], c["vinf_arr"]))
    if args.svg:
        try:
            with open(args.svg, "w", encoding="utf-8") as fh:
                fh.write(transfers.porkchop_svg(grid))
        except OSError as exc:
            raise SystemExit("cannot write %s: %s" % (args.svg, exc.strerror))
        print("wrote %s" % args.svg)
    return 0


def main(argv=None):
    args = build_parser().parse_args(argv)
    return {"run": cmd_run, "list": cmd_list, "state": cmd_state,
            "hohmann": cmd_hohmann, "window": cmd_window,
            "elements": cmd_elements}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
