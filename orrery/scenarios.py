"""Ready-made scenarios and the recorder that turns runs into frames.

Each scenario builder returns a :class:`Scenario` (bodies + integrator
settings + metadata); :func:`run` integrates it and records compact frame
data for the HTML viewer.

* ``inner``    - Sun, Mercury, Venus, Earth, Moon and Mars from a real date.
* ``solar``    - the Sun and all eight planets (Earth+Moon combined).
* ``lagrange`` - Sun + Jupiter with Trojan test particles at and near the
  L4 / L5 points (plus a tadpole and a horseshoe orbit); view it in
  Jupiter's rotating frame to see them.
* ``transfer`` - an Earth -> Mars Hohmann transfer flown with two
  impulsive burns (patched-conic: the probe feels only the Sun).
* ``halley``   - Halley's comet among the planets from its 2061 perihelion.
* ``figure8``  - three equal masses on the figure-eight choreography.
* ``mars2026`` - the real 2026 Earth -> Mars window on a Lambert arc
  between actual planet positions.
"""

import math
from datetime import datetime, timedelta

from . import bodies as B
from . import kepler
from .integrate import Burn, Simulation

__all__ = ["Scenario", "SCENARIOS", "build", "run", "write_csv",
           "DEFAULT_DATE"]

DEFAULT_DATE = datetime(2026, 12, 18)


class Scenario:
    def __init__(self, name, title, description, bodies, dt, duration,
                 record_every, integrator="yoshida", attractors=None,
                 burns=None, frame=None, view_au=2.0, notes=None):
        self.name = name
        self.title = title
        self.description = description
        self.bodies = bodies
        self.dt = dt
        self.duration = duration
        self.record_every = record_every
        self.integrator = integrator
        self.attractors = attractors or {}
        self.burns = burns or []
        self.frame = frame          # suggested rotating-frame body name
        self.view_au = view_au      # suggested half-width of the view
        self.notes = notes or {}
        self.relativity = False     # 1PN correction from the Sun (opt-in)
        self.watch = []             # (body, body) pairs: closest approaches

    def simulation(self):
        """A fresh Simulation on copies of the starting bodies and burns.

        The scenario itself is never mutated, so it can be run repeatedly
        (each run starts from the same state and applies every burn).
        """
        bodies = [B.Body(b.name, b.gm, b.pos, b.vel, b.color)
                  for b in self.bodies]
        burns = [Burn(bn.t, bn.body, list(bn.dv) if bn.mode == "vector"
                      else bn.dv, mode=bn.mode, label=bn.label)
                 for bn in self.burns]
        sim = Simulation(bodies, self.dt, self.integrator,
                         attractors=self.attractors, burns=burns,
                         relativity=self.relativity)
        for a, b in self.watch:
            sim.watch(a, b)
        return sim


def inner(date=DEFAULT_DATE, years=2.0, dt=0.25, integrator="yoshida"):
    names = ("Sun", "Mercury", "Venus", "Earth", "Moon", "Mars")
    return Scenario(
        "inner", "Inner solar system",
        "Sun, Mercury, Venus, Earth, Moon and Mars from their osculating "
        "elements on %s, integrated with mutual gravity." % date.date(),
        B.solar_system(date, names), dt, years * 365.25, 2.0,
        integrator=integrator, view_au=1.8,
        notes={"start": date.isoformat()})


def solar(date=DEFAULT_DATE, years=60.0, dt=2.0, integrator="yoshida6"):
    """Sun and eight planets.

    The 6th-order integrator is the default because at dt = 2 days the
    4th-order one gives Mercury (44 steps per orbit) a spurious perihelion
    precession of ~0.6 deg per year; yoshida6 keeps it under 0.01 deg/yr.
    """
    names = ("Sun",) + B.PLANETS
    return Scenario(
        "solar", "Sun and eight planets",
        "All eight planets from %s (Earth and Moon merged), %g years."
        % (date.date(), years),
        B.solar_system(date, names), dt, years * 365.25, 30.0,
        integrator=integrator, view_au=32.0,
        notes={"start": date.isoformat()})


def lagrange(years=300.0, dt=10.0, integrator="yoshida"):
    """Sun-Jupiter circular orbit plus Trojan test particles."""
    a = 5.2026
    gs, gj = B.GM_SUN, B.GM["Jupiter"]
    mu_tot = gs + gj
    n = math.sqrt(mu_tot / a ** 3)
    # Barycentric circular orbit for the two primaries along +x.
    xs, xj = -a * gj / mu_tot, a * gs / mu_tot
    sun = B.Body("Sun", gs, [xs, 0, 0], [0, n * xs, 0], B.COLORS["Sun"])
    jup = B.Body("Jupiter", gj, [xj, 0, 0], [0, n * xj, 0],
                 B.COLORS["Jupiter"])
    bodies = [sun, jup]

    def trojan(name, lead_deg, dr=0.0, color="#9be29b"):
        # L4/L5 sit at the apex of an equilateral triangle on the Sun-
        # Jupiter line, i.e. 60 deg ahead/behind Jupiter as seen from the
        # Sun, at distance a from both primaries.
        ang = math.radians(lead_deg)
        r = a * (1.0 + dr)
        x = xs + r * math.cos(ang)
        y = r * math.sin(ang)
        return B.Body(name, 0.0, [x, y, 0.0], [-n * y, n * x, 0.0], color)

    bodies += [
        trojan("L4", 60.0, color="#7ee787"),
        trojan("L5", -60.0, color="#79c0ff"),
        trojan("Tadpole", 60.0, dr=0.006, color="#f0a8ff"),
        trojan("Horseshoe", -60.0, dr=0.012, color="#ffb86b"),
    ]
    return Scenario(
        "lagrange", "Trojan points of Jupiter",
        "Sun and Jupiter on a circular orbit with massless Trojans: two "
        "parked exactly at L4/L5, one displaced 0.6%% outward from L4 that "
        "librates in a tadpole loop (~155-year period), and one displaced "
        "1.2%% outward from L5 that is pushed past L3 into a horseshoe "
        "orbit enclosing L3, L4 and L5. Switch the frame to 'rotating "
        "with Jupiter' to see them.",
        bodies, dt, years * 365.25, 60.0, integrator=integrator,
        frame="Jupiter", view_au=7.0,
        notes={"a_jupiter": a, "libration_years":
               kepler.period(a, mu_tot) / 365.25
               / math.sqrt(27.0 * gj / (4.0 * gs))})


def transfer(dt=0.5, integrator="yoshida", extra_days=420.0):
    """Earth -> Mars Hohmann transfer with two impulsive burns."""
    r1, r2 = 1.0, 1.523679
    gs = B.GM_SUN
    h = kepler.hohmann(r1, r2, gs)
    ge = B.GM["Earth"] + B.GM["Moon"]
    gm_ = B.GM["Mars"]
    v_e = math.sqrt((gs + ge) / r1)
    v_m = math.sqrt((gs + gm_) / r2)
    ph = h["phase"]
    earth = B.Body("Earth", ge, [r1, 0, 0], [0, v_e, 0], B.COLORS["Earth"])
    mars = B.Body("Mars", gm_, [r2 * math.cos(ph), r2 * math.sin(ph), 0],
                  [-v_m * math.sin(ph), v_m * math.cos(ph), 0],
                  B.COLORS["Mars"])
    sun = B.Body("Sun", gs, [0, 0, 0], [0, 0, 0], B.COLORS["Sun"])
    probe = B.Body("Probe", 0.0, [r1, 0, 0], [0, math.sqrt(gs / r1), 0],
                   "#ffffff")
    bodies = [sun, earth, mars, probe]
    burns = [
        Burn(0.0, "Probe", h["dv1"], label="trans-Mars injection"),
        Burn(h["t_transfer"], "Probe", h["dv2"], label="Mars orbit insertion"),
    ]
    return Scenario(
        "transfer", "Earth to Mars Hohmann transfer",
        "Idealised circular coplanar Earth and Mars orbits. The probe "
        "leaves Earth's orbit with a %.2f km/s prograde burn, coasts %.0f "
        "days along the transfer ellipse and circularises at Mars with "
        "%.2f km/s. Mars leads by %.1f deg at launch so they meet."
        % (h["dv1"] * B.AU_KM / 86400.0, h["t_transfer"],
           h["dv2"] * B.AU_KM / 86400.0, math.degrees(ph)),
        bodies, dt, h["t_transfer"] + extra_days, 2.0,
        integrator=integrator, attractors={3: [0]}, burns=burns,
        view_au=1.8,
        notes={"dv1_kms": h["dv1"] * B.AU_KM / 86400.0,
               "dv2_kms": h["dv2"] * B.AU_KM / 86400.0,
               "t_transfer_days": h["t_transfer"],
               "phase_deg": math.degrees(ph)})


def mars2026(depart=datetime(2026, 11, 1), tof=292.0, dt=0.5,
             integrator="yoshida", extra_days=200.0):
    """The real 2026 Earth -> Mars window, flown on a Lambert transfer.

    Earth and Mars start from their actual positions on the departure
    date; the probe leaves Earth on the Lambert arc that reaches Mars's
    position ``tof`` days later and matches Mars's velocity there with a
    single vector burn.  The defaults are the lowest-C3 cell of
    ``orrery window`` for 2026.
    """
    from . import transfers
    gs = B.GM_SUN
    arrive = depart + timedelta(days=tof)
    r1, ve = B.planet_heliocentric("Earth", depart)
    r2, vm2 = B.planet_heliocentric("Mars", arrive)
    v1, v2 = kepler.lambert(r1, r2, tof, gs)
    names = ("Sun", "Earth", "Mars")
    planets = B.solar_system(depart, names, barycentric=False)
    probe = B.Body("Probe", 0.0, list(r1), list(v1), "#ffffff")
    bodies = planets + [probe]
    c3 = sum((a - b) ** 2 for a, b in zip(v1, ve)) * transfers.KMS ** 2
    dv2 = [vm2[i] - v2[i] for i in range(3)]
    dv2_kms = math.sqrt(sum(c * c for c in dv2)) * transfers.KMS
    burns = [Burn(tof, "Probe", dv2, mode="vector", label="match Mars velocity")]
    sc = Scenario(
        "mars2026", "Earth to Mars, 2026 window",
        "Real planet positions: launch %s with C3 %.1f km^2/s^2 on the "
        "Lambert arc, arrive %s after %.0f days and match Mars's velocity "
        "with a %.2f km/s burn (the probe feels only the Sun)."
        % (depart.date(), c3, arrive.date(), tof, dv2_kms),
        bodies, dt, tof + extra_days, 2.0, integrator=integrator,
        attractors={3: [0]}, burns=burns, view_au=1.8,
        notes={"start": depart.isoformat(), "arrive": arrive.isoformat(),
               "c3": c3, "tof_days": tof, "dv2_kms": dv2_kms})
    sc.watch = [("Probe", "Mars")]
    return sc


# Osculating heliocentric elements of 1P/Halley for its 2061 perihelion
# (JPL Horizons solution JPL#73, as quoted by Wikipedia): perihelion
# 2061-07-28 17:20 UT, J2000 ecliptic angles in degrees.
HALLEY_PERIHELION = datetime(2061, 7, 28, 17, 20)
HALLEY_ELEMENTS = {"a": 17.737, "e": 0.96658, "inc": 161.96,
                   "node": 59.396, "argp": 112.05}


def halley_body(color="#9fe8ff"):
    """Halley's comet at its 2061 perihelion (heliocentric state)."""
    el = HALLEY_ELEMENTS
    r, v = kepler.elements_to_state(
        el["a"], el["e"], math.radians(el["inc"]), math.radians(el["node"]),
        math.radians(el["argp"]), 0.0, B.GM_SUN)
    return B.Body("Halley", 0.0, r, v, color)


def halley(years=76.0, dt=2.0, integrator="yoshida6"):
    """Halley's comet among the eight planets from its 2061 perihelion."""
    bodies = B.solar_system(HALLEY_PERIHELION, ("Sun",) + B.PLANETS,
                            barycentric=False) + [halley_body()]
    B.recentre(bodies)
    sc = Scenario(
        "halley", "Halley's comet",
        "1P/Halley from its 2061-07-28 perihelion (0.593 AU, retrograde, "
        "e = 0.967) with the Sun and eight planets, %g years: out past "
        "Neptune's orbit to aphelion near 35 AU and back." % years,
        bodies, dt, years * 365.25, 30.0, integrator=integrator,
        view_au=30.0, notes={"start": HALLEY_PERIHELION.isoformat()})
    sc.watch = [("Halley", "Earth"), ("Halley", "Venus")]
    return sc


FIGURE8_PERIOD = 6.32591398


def figure8(periods=3.0, dt=0.002, integrator="yoshida"):
    """Three equal masses chasing each other round a figure-eight.

    The Chenciner-Montgomery choreography with Simo's starting conditions
    (G = m = 1, so each body has GM = 1 in these units; one "day" is one
    time unit and the period is 6.32591398).  Every body follows the same
    curve, a third of a period apart.
    """
    x1, y1 = 0.97000436, -0.24308753
    vx3, vy3 = -0.93240737, -0.86473146
    bodies = [
        B.Body("A", 1.0, [x1, y1, 0.0], [-vx3 / 2, -vy3 / 2, 0.0], "#ff7b72"),
        B.Body("B", 1.0, [-x1, -y1, 0.0], [-vx3 / 2, -vy3 / 2, 0.0], "#7ee787"),
        B.Body("C", 1.0, [0.0, 0.0, 0.0], [vx3, vy3, 0.0], "#79c0ff"),
    ]
    return Scenario(
        "figure8", "Figure-eight three-body orbit",
        "Three equal masses on the Chenciner-Montgomery figure-eight "
        "choreography (dimensionless units: G = m = 1, period %.4f). Each "
        "body traces the same curve a third of a period behind the next."
        % FIGURE8_PERIOD,
        bodies, dt, periods * FIGURE8_PERIOD, FIGURE8_PERIOD / 120.0,
        integrator=integrator, view_au=1.3,
        notes={"period": FIGURE8_PERIOD})


SCENARIOS = {"figure8": figure8, "halley": halley, "inner": inner, "solar": solar, "lagrange": lagrange,
             "transfer": transfer, "mars2026": mars2026}


def build(name, **kwargs):
    try:
        builder = SCENARIOS[name]
    except KeyError:
        raise ValueError("unknown scenario %r (choose from %s)"
                         % (name, ", ".join(sorted(SCENARIOS))))
    return builder(**kwargs)


def run(scenario, scale=1e5):
    """Integrate a scenario and record frames for the viewer.

    Positions are stored as integers in units of ``1/scale`` AU (x, y in
    the ecliptic plane).  Returns a JSON-ready dict.
    """
    sim = scenario.simulation()
    times, frames, energy, states = [], [], [], []

    def record(s):
        times.append(round(s.t, 4))
        states.append((s.t, [(tuple(b.pos), tuple(b.vel)) for b in s.bodies]))
        row = []
        for b in s.bodies:
            row.append(int(round(b.pos[0] * scale)))
            row.append(int(round(b.pos[1] * scale)))
        frames.append(row)
        energy.append(float("%.3e" % s.energy_error()))

    sim.run(scenario.duration, scenario.record_every, record)
    return {
        "name": scenario.name,
        "title": scenario.title,
        "description": scenario.description,
        "integrator": scenario.integrator,
        "dt": scenario.dt,
        "scale": scale,
        "start": scenario.notes.get("start"),
        "frame": scenario.frame,
        "view_au": scenario.view_au,
        "bodies": [{"name": b.name, "color": b.color,
                    "massive": b.gm != 0.0,
                    "radius": _marker_radius(b)} for b in sim.bodies],
        "burns": [{"t": round(bn.t, 3), "body": bn.body, "label": bn.label}
                  for bn in scenario.burns],
        "times": times,
        "frames": frames,
        "energy": energy,
        "stats": {
            "closest": [{"a": sim.bodies[a].name, "b": sim.bodies[b].name,
                         "au": d, "t": round(t, 4)}
                        for (a, b), (d, t) in sim._watches.items()],
            "steps": sim.steps,
            "days": round(sim.t, 3),
            "energy_drift": sim.energy_error(),
            "momentum_drift": sim.momentum_error(),
            "angular_momentum_drift": sim.angular_momentum_error(),
        },
        "notes": scenario.notes,
        "units": "dimensionless" if scenario.name == "figure8" else "au-day",
        "_sim": sim,
        "_states": states,
    }


def _marker_radius(b):
    if b.name == "Sun":
        return 7
    if b.gm == 0.0:
        return 2.5
    if b.gm > 1e-8:        # gas giants
        return 5
    return 3.5


def write_csv(path_or_file, results):
    """Write full-precision recorded states of one or more runs as CSV.

    Columns: scenario, t (days), body, x, y, z (AU), vx, vy, vz (AU/day),
    one row per body per recorded frame, in the frame of the integration
    (barycentric for the solar-system runs).  Returns the row count.
    """
    import csv

    own = isinstance(path_or_file, str)
    fh = open(path_or_file, "w", newline="", encoding="utf-8") if own else path_or_file
    try:
        w = csv.writer(fh)
        w.writerow(["scenario", "t", "body", "x", "y", "z", "vx", "vy", "vz"])
        rows = 0
        for res in results:
            names = [b["name"] for b in res["bodies"]]
            for t, bodies in res["_states"]:
                for name, (pos, vel) in zip(names, bodies):
                    w.writerow([res["name"], repr(round(t, 9)), name]
                               + [repr(c) for c in pos] + [repr(c) for c in vel])
                    rows += 1
        return rows
    finally:
        if own:
            fh.close()
