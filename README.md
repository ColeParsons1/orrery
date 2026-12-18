# orrery

N-body orbital mechanics sandbox: symplectic integration, the real solar
system from embedded orbital elements, Lagrange-point dynamics and
impulsive-burn transfers, with a self-contained HTML canvas playback.
Pure Python 3, standard library only.

Open [`orbit.html`](orbit.html) (see *Viewing in a browser*) to watch four
pre-computed runs: the inner planets, all eight planets over 60 years,
Jupiter's Trojan points in the co-rotating frame, and an Earth-to-Mars
Hohmann transfer.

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
  transfer budgets (burns, coast time, launch phase angle).
- **`orrery/bodies.py`** - Sun, eight planets and the Moon: JPL approximate
  elements (Standish, valid 1800-2050), mean lunar elements, IAU mass
  ratios, Julian Dates, barycentric recentring.
- **`orrery/integrate.py`** - `Simulation` with `leapfrog` (2nd order) and
  `yoshida` (4th order) steppers, O(N^2) pairwise gravity, test particles,
  attractor restriction, `Burn` events, exact-duration runs, energy /
  momentum / angular-momentum drift.
- **`orrery/scenarios.py`** - `inner`, `solar`, `lagrange` (Sun-Jupiter
  plus Trojans at L4/L5 and two displaced into tadpole librations) and
  `transfer` (Earth->Mars Hohmann with two burns), plus the frame recorder.
- **`orrery/viewer.py`** - `orbit.html`: play/pause, speed, scrubber,
  trails with selectable length, zoom slider + mouse-wheel zoom with an AU
  scale bar, drag to pan, centre on any body, inertial or co-rotating
  frame, legend, burn annotations and a log-scale energy-drift chart.
- **`orrery/cli.py`** - `run`, `list`, `state`, `hohmann` commands.

## Requirements

- Python 3.9+ (tested on 3.9.6)
- No third-party packages

## Usage

Build the committed viewer (all four scenarios, ~5 s):

```text
$ python3 -m orrery run --out orbit.html
inner     Inner solar system                 2922 steps      2.0 yr  dE/E -2.53e-10  dL/L 1.0e-15  367 frames  0.4s
solar     Sun and eight planets             10958 steps     60.0 yr  dE/E +1.66e-09  dL/L 1.2e-14  732 frames  3.1s
lagrange  Trojan points of Jupiter          10958 steps    300.0 yr  dE/E -8.44e-15  dL/L 4.6e-15  1828 frames  1.1s
transfer  Earth to Mars Hohmann transfer     1358 steps      1.9 yr  dE/E -8.69e-15  dL/L 1.3e-15  341 frames  0.1s
          burns 2.945 + 2.649 km/s, 258.9-day coast, probe-Mars separation at end 18309 km
wrote orbit.html (355 KB)
```

Each line reports steps, simulated years, the final relative energy error,
the angular-momentum error and the frame count.

Single scenarios and overrides:

```sh
python3 -m orrery list
python3 -m orrery run --scenario inner --date 2030-06-01 --years 3 --out out/inner.html
python3 -m orrery run --scenario lagrange --integrator leapfrog --dt 5 --out out/trojans.html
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

`orbit.html` is a single file with the run data embedded (about 355 KB, no
external scripts). From the repo root:

```sh
python3 -m http.server 8000
```

then open <http://localhost:8000/orbit.html>. Pick a scenario at the top;
for the Trojans, the frame defaults to "rotating with Jupiter" so the L4/L5
points stand still and the displaced particles trace tadpole loops. Space
toggles play/pause, the mouse wheel zooms, dragging pans.

## Tests

```sh
python3 -m unittest discover -s tests -v
```

```text
----------------------------------------------------------------------
Ran 42 tests in 5.902s

OK
```

What is checked:

- **Two-body vs analytic Kepler**: a Sun + Jupiter-mass pair on an e = 0.3
  orbit stays within 0.1% of the semi-major axis of the exact solution over
  five orbits (Yoshida at dt = 1 d, leapfrog at dt = 0.1 d), also at
  e = 0.7, and Yoshida shows 4th-order convergence.
- **Energy drift**: relative energy error stays below 1e-6 for the inner
  solar system (2 yr) and all eight planets (20 yr); leapfrog's error
  oscillates in a fixed envelope instead of growing; momentum and angular
  momentum are conserved to ~1e-14.
- **Circular orbit stability**: radius constant to 1e-6 over 50 orbits and
  the particle returns to its start after exactly 50 periods.
- Time reversibility, massless particles exerting no force, attractor
  restriction, burns landing exactly on their epoch, Kepler solver /
  element round trips, Hohmann numbers, Earth perihelion / aphelion 2026,
  Jupiter's 2026 opposition, Moon distance, barycentric start, the transfer
  probe meeting Mars within 300,000 km and circularising, L4/L5 particles
  holding 60 deg and tadpole libration staying bounded, deterministic runs,
  and the viewer / CLI.

## Roadmap

- Adaptive or individual time steps (Mercury limits the global dt)
- Gravity assists and Lambert-solver transfers between real planet
  positions, with patched-conic sphere-of-influence switching
- General relativity correction for Mercury's perihelion precession
- Barnes-Hut or pairwise-batched forces for many-particle disks
- 3D view toggle in the viewer and per-body orbital-element readouts

## License

MIT - see [LICENSE](LICENSE).
