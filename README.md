# orrery

N-body orbital mechanics sandbox: symplectic integration, the real solar
system from embedded orbital elements, Lagrange-point dynamics and
impulsive-burn transfers, with a self-contained HTML canvas playback.
Pure Python 3, standard library only.

Open [`orbit.html`](orbit.html) (see *Viewing in a browser*) to watch seven
pre-computed runs: the inner planets, all eight planets over 60 years,
Jupiter's Trojan points in the co-rotating frame, an idealised
Earth-to-Mars Hohmann transfer, the real 2026 Mars window flown on a
Lambert arc, Halley's comet from its 2061 perihelion, and the three-body
figure-eight choreography.

## The hard system

The core engine is the **symplectic integrator**
(`orrery/integrate.py`): kick-drift-kick velocity-Verlet (leapfrog, 2nd
order), Yoshida's 4th-order composition and his 6th-order composition.
The hard problem it must get
right is **long-horizon orbital accuracy**: over many orbits the
integrated positions must track the analytic Kepler two-body solution to a
small fraction of the semi-major axis, energy must stay bounded (symplectic
integrators oscillate, they don't drift), and momentum and angular
momentum must be conserved to machine precision — all on the real solar
system (Sun + 8 planets + Moon, multi-year spans), not just toy pairs.

How it is scored, with the measured values as of 2026-12-18:

- **Kepler tracking** (Sun + Jupiter-mass planet, barycentric, checked
  against `kepler.propagate` at every completed orbit). The bar is a
  worst position error below 1e-3 of the semi-major axis over 5 orbits.
  Measured: Yoshida at dt = 1 day, e = 0.3 — worst error **8.1e-06 a**
  over 5 orbits; leapfrog at dt = 0.1 day — **1.2e-04 a**; Yoshida at
  e = 0.7 — **8.5e-06 a** over 4 orbits. All are 100x+ inside the bar.
- **6th-order composition** (`yoshida6`, Yoshida 1990 solution A): the
  2-orbit error falls **3.6e-05 -> 5.9e-07 -> 9.4e-09 a** as dt halves
  8 -> 4 -> 2 days (ratios 61 and 63, i.e. 6th order), and at equal
  force evaluations it is **47x** more accurate than `yoshida`.
- **General relativity** (`--relativity`, 1PN Schwarzschild term from
  the Sun): Sun + Mercury over 41 orbits, the perihelion advance relative
  to a Newtonian run is **42.983 arcsec/century** against the textbook
  6 pi GM / (c^2 a (1 - e^2)) value of **42.980** (0.005% apart).
- **Halley's comet, 75 years backwards**: starting from the JPL
  osculating elements at the 2061-07-28 perihelion, reversing time and
  integrating with the Sun and eight planets, the comet's previous
  perihelion comes out on **1986-02-08 17:20 UT at q = 0.587 AU** with
  the scenario's 2-day `yoshida6` steps (the same with 1-day steps;
  observed: 1986-02-09, 0.587 AU) — under a day off after 27,566 days,
  without modelling Halley's outgassing forces.
- **Halley in 2061**: with 0.25-day steps from perihelion, the closest
  approach to Venus comes out at **0.0544 AU on 2061-08-20** (published
  0.0543 AU, same day) and to Earth on **2061-07-29**, one day after
  perihelion as published.
- **Energy conservation**, full solar system (Sun + 8 planets, Yoshida,
  dt = 2 d): max relative energy error over **20 simulated years** is
  **3.4e-07** (test bar 1e-6); angular momentum to **2.2e-15**.
- **Shipped 60-year solar run** (`yoshida6`, dt = 2 d): final dE/E
  **+2.6e-12**, dL/L **6.8e-15**. Mercury's perihelion stays put: the
  4th-order method at this step had precessed it a spurious 15 deg in 20
  years (Mercury gets only 44 steps per orbit), which the 6th-order
  default cuts to under 0.2 deg (a regression test guards it).
- **Scale and speed**: the Sun and all eight planets at **~12 simulated
  years per second** for the 60-year solar scenario with `yoshida6`
  (10,958 steps in 4.9 s; ~27 years/s with the 4th-order method); the inner system with the Moon (dt =
  0.25 d) runs at ~7 simulated years per second.

The scoreboard is fully runnable:

```sh
python3 -m unittest discover -s tests -v      # 80 tests, ~19 s — see "Tests"
python3 -m orrery run --out orbit.html         # rebuilds every scenario, prints dE/E per run
```

## Overview

Units are AU, days and gravitational parameters GM in AU^3/day^2, so G
never appears. `orrery`:

- turns J2000 mean orbital elements (with century rates) into heliocentric
  state vectors for any date, splits Earth and Moon about their barycentre,
  and recentres the system on its centre of mass;
- integrates the bodies with a fixed-step symplectic integrator
  (kick-drift-kick leapfrog or Yoshida's 4th-order composition), tracking
  energy, linear momentum and angular momentum;
- supports massless test particles, optional per-particle attractor sets
  (patched-conic legs) and scheduled impulsive burns that land exactly on
  their epochs - no rocket engines or continuous thrust;
- checks everything against analytic two-body Kepler motion; and
- records compact frames into a single-file canvas viewer.

## Features

- **`orrery/kepler.py`** - Kepler's equation (Newton, all e < 1), elements
  <-> state vectors, analytic propagation, period, vis-viva, Hohmann
  transfer budgets (burns, coast time, launch phase angle) and a
  universal-variable Lambert solver (matches Curtis example 5.2 to 1e-4
  km/s and recovers propagated orbits to 1e-10 AU/day).
- **`orrery/bodies.py`** - Sun, eight planets and the Moon: JPL approximate
  elements (Standish, valid 1800-2050), mean lunar elements, IAU mass
  ratios, Julian Dates, barycentric recentring.
- **`orrery/integrate.py`** - `Simulation` with `leapfrog` (2nd order),
  `yoshida` (4th order) and `yoshida6` (6th order) steppers, O(N^2) pairwise gravity, test particles,
  attractor restriction, `Burn` events, exact-duration runs, energy /
  momentum / angular-momentum drift, optional 1PN relativity, and
  `reverse()` to run time backwards, and `watch(a, b)` /
  `closest_approach(a, b)` to track the closest approach of any pair.
- **`orrery/scenarios.py`** - `inner`, `solar`, `lagrange` (Sun-Jupiter
  plus Trojans at L4/L5, one displaced into a tadpole libration and one
  pushed into a horseshoe orbit) and
  `transfer` (Earth->Mars Hohmann with two burns) and `mars2026` (real
  planet positions, Lambert arc from the 2026 window, one vector burn to
  match Mars), `halley` (1P/Halley among the planets from its 2061
  perihelion) and `figure8` (Chenciner-Montgomery choreography; returns
  to its start to 4e-8 after one period), plus the frame recorder.
- **CSV export** - `run --csv FILE` writes every recorded state
  (scenario, t, body, x, y, z, vx, vy, vz) at full precision for
  plotting or analysis elsewhere.
- **`orrery/viewer.py`** - `orbit.html`: play/pause, speed, scrubber,
  trails with selectable length, zoom slider + mouse-wheel zoom with an AU
  scale bar, drag to pan, centre on any body, inertial or co-rotating
  frame, legend, burn annotations, a log-scale energy-drift chart, and a
  per-body readout (distance from the Sun, in-plane speed in km/s, and
  the closest / farthest distance over the run; dimensionless units for
  `figure8`).
- **`orrery/transfers.py`** - porkchop grids of Lambert transfers
  between real planet positions (C3, departure / arrival v-infinity) and
  an SVG porkchop plot.
- **`orrery/cli.py`** - `run`, `list`, `state`, `hohmann`, `window`,
  `elements` commands.

## Requirements

- Python 3.9+ (tested on 3.9.6)
- No third-party packages

## Usage

Build the committed viewer (all seven scenarios, ~8 s):

```text
$ python3 -m orrery run --out orbit.html
inner     Inner solar system                 2922 steps      2.0 yr  dE/E -2.53e-10  dL/L 1.0e-15  367 frames  0.3s
solar     Sun and eight planets             10958 steps     60.0 yr  dE/E +2.63e-12  dL/L 6.8e-15  732 frames  5.1s
lagrange  Trojan points of Jupiter          10958 steps    300.0 yr  dE/E -8.44e-15  dL/L 4.6e-15  1828 frames  0.8s
transfer  Earth to Mars Hohmann transfer     1358 steps      1.9 yr  dE/E -8.69e-15  dL/L 1.3e-15  341 frames  0.1s
          burns 2.945 + 2.649 km/s, 258.9-day coast, probe-Mars separation at end 18309 km
mars2026  Earth to Mars, 2026 window          984 steps      1.3 yr  dE/E -4.80e-12  dL/L 2.0e-15  247 frames  0.1s
          closest Probe-Mars: 3598 km at 2027-12-02 12:00 (sampled every step)
          C3 9.17 km2/s2, 292-day coast, arrival burn 2.71 km/s, probe-Mars separation at end 9515 km
halley    Halley's comet                    13880 steps     76.0 yr  dE/E +3.06e-10  dL/L 1.3e-14  927 frames  7.3s
          closest Halley-Earth: 0.1028 AU at 2134-05-05 17:20 (sampled every step)
          closest Halley-Venus: 0.0585 AU at 2061-08-19 17:20 (sampled every step)
figure8   Figure-eight three-body orbit      9489 steps      3.0 T   dE/E +2.16e-14  dL/L 1.2e-14  361 frames  0.4s
wrote orbit.html (542 KB)
```

Each line reports steps, simulated years, the final relative energy error,
the angular-momentum error and the frame count. Scenarios with watched
pairs also print their closest approach, checked after every step (so
to the scenario's step size: with `--dt 0.25`, Halley passes Venus at
0.0544 AU on 2061-08-20, matching the published 0.0543 AU). `figure8` is in
dimensionless units (G = m = 1), so its span is in orbital periods (T);
with `--scenario figure8`, `--years` counts periods and `--dt` is in those
units, while `--scenario all` leaves it at its own defaults.

Single scenarios and overrides:

```sh
python3 -m orrery list
python3 -m orrery run --scenario inner --date 2030-06-01 --years 3 --out out/inner.html
python3 -m orrery run --scenario lagrange --integrator leapfrog --dt 5 --out out/trojans.html
python3 -m orrery run --scenario inner --integrator yoshida6 --dt 1 --out out/inner6.html
python3 -m orrery run --scenario inner --relativity --out out/inner-gr.html   # 1PN term on
python3 -m orrery run --scenario transfer --out out/t.html --csv out/t.csv  # + 1364 CSV rows
python3 -m orrery run --scenario transfer --record-every 10 --out out/t10.html  # 69 frames instead of 341
python3 -m orrery run --scenario solar --years 165 --dt 4 --out out/neptune-year.html
```

Transfer budget between circular heliocentric orbits:

```text
$ python3 -m orrery hohmann
Hohmann transfer 1.0000 AU -> 1.5237 AU
  transfer semi-major axis  1.2618 AU
  departure burn            +2.945 km/s
  arrival burn              +2.649 km/s
  total delta-v             5.594 km/s
  coast time                258.9 days
  target lead at launch     44.3 deg
  launch windows every      779.9 days (synodic period)
```

Named planets use their mean distances; an inward transfer shows
negative (retrograde) burns. The synodic period is how often the
geometry repeats (Earth-Mars 779.9 d, Earth-Venus 583.9 d):

```sh
python3 -m orrery hohmann --from Earth --to Venus
python3 -m orrery hohmann --from Earth --to Jupiter
```

Launch windows between real planet positions (a Lambert solve for every
departure date / flight time on the grid, scored by launch energy C3 and
arrival v-infinity), with an optional porkchop plot:

```text
$ python3 -m orrery window --svg out/porkchop.svg
Earth -> Mars: 61 departures x 76 flight times (4636 transfers)
  lowest launch energy     depart 2026-11-01  arrive 2027-08-20  (292 d)  C3   9.17 km2/s2  v-inf dep 3.03 / arr 2.71 km/s
  lowest total v-infinity  depart 2026-11-01  arrive 2027-09-05  (308 d)  C3   9.23 km2/s2  v-inf dep 3.04 / arr 2.57 km/s
wrote out/porkchop.svg
```

The plot shows the classic two lobes (short-way and long-way
transfers) around the 2026 Mars opportunity; open it at
<http://localhost:8000/out/porkchop.svg> with the server below. Options:
`--from`/`--to` planet names, `--start`, `--days`, `--tof MIN MAX`,
`--step`.

Osculating elements after an N-body run, next to the mean-element
prediction for the same date - the gap is the planets' mutual
perturbation (Jupiter and Saturn's 900-year great inequality shows up as
Saturn's a and e drifting from their mean values):

```text
$ python3 -m orrery elements
Osculating heliocentric elements on 2076-12-17 after 50 years of N-body integration from 2026-12-18
body           a AU     mean a         e       mean e     i deg lon peri
Mercury    0.387099   0.387100  0.205658     0.205651    7.0005    77.43
Venus      0.723336   0.723339  0.006795     0.006745    3.3941   131.69
Earth      0.999993   1.000007  0.016666     0.016677    0.0100   102.93
Mars       1.523562   1.523725  0.093473     0.093455    1.8436   336.48
Jupiter    5.202159   5.202798  0.049053     0.048284    1.3026    15.03
Saturn     9.571697   9.535713  0.050418     0.053469    2.4877    93.04
Uranus    19.179991  19.187655  0.047696     0.047224    0.7702   179.15
Neptune   30.077398  30.070125  0.005924     0.008630    1.7674    34.02
```

Planet positions from the embedded elements:

```text
$ python3 -m orrery state --date 2026-12-18
Heliocentric ecliptic J2000 positions on 2026-12-18
body           x AU       y AU       z AU      r AU  lon deg
Mercury    -0.23182   -0.39844   -0.01130   0.46111   239.81
Venus      -0.34521    0.62956    0.02857   0.71856   118.74
Earth       0.07401    0.98125   -0.00006   0.98404    85.69
Mars       -0.87198    1.38482    0.05040   1.63726   122.20
Jupiter    -3.91929    3.61060    0.07269   5.32940   137.35
Saturn      9.14144    2.20289   -0.40208   9.41171    13.55
Uranus      8.65227   17.38825   -0.04761  19.42204    63.55
Neptune    29.82325    1.62145   -0.72066  29.87599     3.11
Moon is 384645 km from Earth
```

### Library use

```python
from datetime import datetime
from orrery import bodies, kepler
from orrery.integrate import Simulation, Burn

system = bodies.solar_system(datetime(2026, 12, 18), ("Sun", "Earth", "Moon", "Mars"))
sim = Simulation(system, dt=0.25, integrator="yoshida")
sim.run(365.25)
print(sim.body("Mars").pos, sim.energy_error())

# A test particle on a circular 1 AU orbit, raised by a prograde burn at day 30
sun = bodies.Body("Sun", bodies.GM_SUN, [0, 0, 0], [0, 0, 0])
probe = bodies.Body("Probe", 0.0, [1, 0, 0], [0, bodies.GM_SUN ** 0.5, 0])
sim = Simulation([sun, probe], 0.5, burns=[Burn(30.0, "Probe", 0.0017)])
sim.run(200.0)
print(kepler.state_to_elements(probe.pos, probe.vel, bodies.GM_SUN)["a"])
```

## Viewing in a browser

`orbit.html` is a single file with the run data embedded (about 541 KB, no
external scripts). From the repo root:

```sh
python3 -m http.server 8000
```

then open <http://localhost:8000/orbit.html>. Pick a scenario at the top;
for the Trojans, the frame defaults to "rotating with Jupiter" so the L4/L5
points stand still, one displaced particle traces a tadpole loop round
L4 and the other a horseshoe that swings through L3. Space
toggles play/pause, the mouse wheel zooms, dragging pans.

## Tests

```sh
python3 -m unittest discover -s tests -v
```

```text
----------------------------------------------------------------------
Ran 80 tests in 18.721s

OK
```

What is checked (bar → measured):

- **Two-body vs analytic Kepler**: a Sun + Jupiter-mass pair must stay
  within 0.1% (1e-3 a) of the exact solution over five orbits — measured
  8.1e-06 a (Yoshida dt = 1 d, e = 0.3), 1.2e-04 a (leapfrog dt = 0.1 d),
  8.5e-06 a (Yoshida dt = 0.25 d, e = 0.7, four orbits) — and Yoshida
  shows 4th-order convergence (halving dt cuts the error by >10x).
- **Energy drift**: relative energy error must stay below 1e-6 for the
  inner solar system (2 yr) and all eight planets (20 yr) — measured
  3.4e-07 over 20 years; leapfrog's error oscillates in a fixed envelope
  instead of growing; momentum and angular momentum are conserved to
  ~1e-14 (measured 2.2e-15 for angular momentum).
- **Circular orbit stability**: radius constant to 1e-6 over 50 orbits and
  the particle returns to its start after exactly 50 periods.
- Time reversibility, massless particles exerting no force, attractor
  restriction, burns landing exactly on their epoch, Kepler solver /
  element round trips, Hohmann numbers, Earth perihelion / aphelion 2026,
  Jupiter's 2026 opposition, Moon distance, barycentric start, the transfer
  probe meeting Mars within 300,000 km and circularising, L4/L5 particles
  holding 60 deg, tadpole libration staying bounded with a period within
  6% of the linear theory (measured 154 yr vs 148), the horseshoe
  orbit passing L3 without approaching Jupiter, deterministic runs,
  and the viewer / CLI.
- **Later additions**: 6th-order convergence of `yoshida6`; Mercury's
  1PN perihelion advance (42.98"/century); Lambert solutions (Curtis
  5.2, propagated elliptic and hyperbolic orbits); the 2026 Mars window
  and its N-body flight; Halley back-integrated to its 1986 perihelion and
  its 2061 Venus / Earth approaches; the figure-eight choreography
  closing after one period; no spurious Mercury precession in the solar
  run; repeat runs starting fresh; burn, coincident-body and CLI input
  validation; closest-approach tracking; CSV export and frame spacing;
  the viewer's readout and dimensionless units.

## Roadmap

The integrator's accuracy is the project's center of gravity, so most of
the remaining work is hard-problem work:

- **Adaptive or per-body time steps** — Mercury's 88-day period currently
  limits the global dt; block-timestep or individual-step schemes would
  speed up the inner system without giving up symplecticity.
- **Kepler splitting** — integrate the Keplerian part exactly and
  compose only the interaction kicks (Wisdom-Holman style) to push the
  5-orbit Kepler error below 1e-8 a at day-scale steps.
- **Full EIH relativity** — the current 1PN term treats every body as a
  test particle of the Sun; the Einstein-Infeld-Hoffmann equations would
  add planet-planet and Sun-recoil terms (and a conserved 1PN energy to
  score against).
- **Round-off-controlled long runs** — compensated summation in the
  energy diagnostics and drifts, targeting 1000-year Trojan integrations
  with the same bounded error envelope.
- **Barnes-Hut or pairwise-batched forces** for many-particle disks.
- Gravity assists and multi-revolution Lambert transfers, with
  patched-conic sphere-of-influence switching.
- Viewer polish (3D toggle, per-body orbital-element readouts) after the
  solver work above.

## License

MIT - see [LICENSE](LICENSE).
