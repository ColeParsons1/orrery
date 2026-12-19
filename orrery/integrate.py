"""Symplectic N-body integration with conserved-quantity tracking.

The :class:`Simulation` holds a list of :class:`~orrery.bodies.Body` and
advances it with either

* ``"leapfrog"`` - kick-drift-kick velocity Verlet (2nd order), or
* ``"yoshida"`` - Yoshida's 4th-order composition of leapfrog steps, or
* ``"yoshida6"`` - Yoshida's 6th-order composition (solution A, seven
  leapfrog sub-steps per step).

Both are symplectic and time-reversible, so energy errors oscillate
instead of growing secularly.  Bodies with ``gm == 0`` are test particles:
they feel gravity but exert none.  A test particle can optionally be
restricted to a subset of attractors (``attractors={idx: [0]}`` makes it
feel only body 0 - the patched-conic approximation used for transfers).

Scheduled impulsive burns (instantaneous velocity changes, no engines or
mass flow) are applied exactly at their epoch between steps.
"""

import math

__all__ = ["Simulation", "Burn", "total_energy", "linear_momentum",
           "angular_momentum", "INTEGRATORS"]

_CBRT2 = 2.0 ** (1.0 / 3.0)
_W1 = 1.0 / (2.0 - _CBRT2)
_W0 = -_CBRT2 / (2.0 - _CBRT2)
# Yoshida (1990) drift (c) and kick (d) coefficients.
_YC = (_W1 / 2.0, (_W0 + _W1) / 2.0, (_W0 + _W1) / 2.0, _W1 / 2.0)
_YD = (_W1, _W0, _W1)

# Yoshida (1990) 6th-order "solution A": seven leapfrog sub-steps with
# weights w3 w2 w1 w0 w1 w2 w3.
_Y6_W1 = -1.17767998417887
_Y6_W2 = 0.235573213359357
_Y6_W3 = 0.784513610477560
_Y6_W0 = 1.0 - 2.0 * (_Y6_W1 + _Y6_W2 + _Y6_W3)
_Y6 = (_Y6_W3, _Y6_W2, _Y6_W1, _Y6_W0, _Y6_W1, _Y6_W2, _Y6_W3)


def _drift_kick_coefficients(weights):
    """Drift/kick coefficients of a symmetric composition of leapfrog steps.

    Each leapfrog sub-step of weight w is drift(w/2) kick(w) drift(w/2);
    adjacent drifts merge, giving len(weights)+1 drifts and len(weights)
    kicks.
    """
    drifts = [weights[0] / 2.0]
    for a, b in zip(weights, weights[1:]):
        drifts.append((a + b) / 2.0)
    drifts.append(weights[-1] / 2.0)
    return tuple(drifts), tuple(weights)


_Y6C, _Y6D = _drift_kick_coefficients(_Y6)

INTEGRATORS = ("leapfrog", "yoshida", "yoshida6")

# Speed of light in AU/day (299792.458 km/s, IAU 2012 au).
C_AU_PER_DAY = 299792.458 * 86400.0 / 149597870.7


class Burn:
    """An impulsive velocity change.

    ``mode`` is ``"prograde"`` (``dv`` is a signed speed along the current
    velocity direction) or ``"vector"`` (``dv`` is a 3-vector).
    """

    def __init__(self, t, body, dv, mode="prograde", label=""):
        self.t = float(t)
        self.body = body
        self.dv = dv
        self.mode = mode
        self.label = label
        self.applied_at = None

    def apply(self, b):
        if self.mode == "prograde":
            speed = math.sqrt(sum(c * c for c in b.vel))
            if speed == 0.0:
                raise ValueError("prograde burn on %r, which is at rest: "
                                 "use mode='vector'" % b.name)
            for i in range(3):
                b.vel[i] += self.dv * b.vel[i] / speed
        else:
            for i in range(3):
                b.vel[i] += self.dv[i]


def total_energy(bodies):
    """Kinetic + potential energy (in GM units; constant G factored out)."""
    ke = 0.0
    pe = 0.0
    n = len(bodies)
    for i in range(n):
        bi = bodies[i]
        if bi.gm == 0.0:
            continue
        ke += 0.5 * bi.gm * (bi.vel[0] ** 2 + bi.vel[1] ** 2 + bi.vel[2] ** 2)
        for j in range(i + 1, n):
            bj = bodies[j]
            if bj.gm == 0.0:
                continue
            dx = bi.pos[0] - bj.pos[0]
            dy = bi.pos[1] - bj.pos[1]
            dz = bi.pos[2] - bj.pos[2]
            pe -= bi.gm * bj.gm / math.sqrt(dx * dx + dy * dy + dz * dz)
    return ke + pe


def linear_momentum(bodies):
    return [sum(b.gm * b.vel[i] for b in bodies) for i in range(3)]


def angular_momentum(bodies):
    lx = ly = lz = 0.0
    for b in bodies:
        x, y, z = b.pos
        vx, vy, vz = b.vel
        lx += b.gm * (y * vz - z * vy)
        ly += b.gm * (z * vx - x * vz)
        lz += b.gm * (x * vy - y * vx)
    return [lx, ly, lz]


class Simulation:
    """Fixed-step symplectic integrator over a list of bodies."""

    def __init__(self, bodies, dt, integrator="yoshida", attractors=None,
                 burns=None, relativity=False):
        if integrator not in INTEGRATORS:
            raise ValueError("integrator must be one of %s" % (INTEGRATORS,))
        if dt <= 0.0:
            raise ValueError("dt must be positive")
        self.bodies = bodies
        self.dt = float(dt)
        self.integrator = integrator
        self.t = 0.0
        self.steps = 0
        self.attractors = dict(attractors or {})
        self.relativity = bool(relativity)
        # 1PN source: the most massive body (the Sun in every scenario).
        self._central = max(range(len(bodies)), key=lambda i: bodies[i].gm)
        self.burns = sorted(burns or [], key=lambda b: b.t)
        self._index = {b.name: i for i, b in enumerate(bodies)}
        for burn in self.burns:
            self._check_burn(burn)
        self._massive = [i for i, b in enumerate(bodies) if b.gm != 0.0]
        for i in self._massive:
            for j, other in enumerate(bodies):
                if j == i or bodies[i].pos != other.pos:
                    continue
                # A restricted test particle ignores bodies outside its set.
                if other.gm == 0.0 and i not in self.attractors.get(j, [i]):
                    continue
                raise ValueError("%r and %r start at the same position; "
                                 "their mutual force would be infinite"
                                 % (bodies[i].name, other.name))
        self._acc = None
        self._watches = {}
        self.e0 = total_energy(bodies)
        self.p0 = linear_momentum(bodies)
        self.l0 = angular_momentum(bodies)

    # -- forces -----------------------------------------------------------
    def accelerations(self):
        bodies = self.bodies
        n = len(bodies)
        pos = [b.pos for b in bodies]
        ax = [0.0] * n
        ay = [0.0] * n
        az = [0.0] * n
        massive = self._massive
        # Mutual attraction between massive bodies (each pair once).
        for a_i, i in enumerate(massive):
            xi, yi, zi = pos[i]
            gi = bodies[i].gm
            for j in massive[a_i + 1:]:
                xj, yj, zj = pos[j]
                dx = xj - xi
                dy = yj - yi
                dz = zj - zi
                r2 = dx * dx + dy * dy + dz * dz
                inv3 = 1.0 / (r2 * math.sqrt(r2))
                fi = bodies[j].gm * inv3
                fj = gi * inv3
                ax[i] += fi * dx
                ay[i] += fi * dy
                az[i] += fi * dz
                ax[j] -= fj * dx
                ay[j] -= fj * dy
                az[j] -= fj * dz
        # Test particles feel the massive bodies (or a chosen subset).
        for k, b in enumerate(bodies):
            if b.gm != 0.0:
                continue
            xk, yk, zk = pos[k]
            for j in self.attractors.get(k, massive):
                xj, yj, zj = pos[j]
                dx = xj - xk
                dy = yj - yk
                dz = zj - zk
                r2 = dx * dx + dy * dy + dz * dz
                f = bodies[j].gm / (r2 * math.sqrt(r2))
                ax[k] += f * dx
                ay[k] += f * dy
                az[k] += f * dz
        if self.relativity:
            self._add_relativity(ax, ay, az)
        return ax, ay, az

    def _add_relativity(self, ax, ay, az):
        """Add the 1PN (Schwarzschild) correction from the central body.

        For each other body, with r and v relative to the centre,
            a = GM / (c^2 r^3) * ((4 GM / r - v^2) r + 4 (r.v) v),
        the test-particle limit of the Einstein-Infeld-Hoffmann equations
        that produces Mercury's 43 arcsec/century perihelion advance.  The
        tiny reaction on the centre is neglected.
        """
        c2 = C_AU_PER_DAY ** 2
        sun = self.bodies[self._central]
        gm = sun.gm
        sx, sy, sz = sun.pos
        su, sv, sw = sun.vel
        for k, b in enumerate(self.bodies):
            if k == self._central:
                continue
            rx, ry, rz = b.pos[0] - sx, b.pos[1] - sy, b.pos[2] - sz
            vx, vy, vz = b.vel[0] - su, b.vel[1] - sv, b.vel[2] - sw
            r2 = rx * rx + ry * ry + rz * rz
            r = math.sqrt(r2)
            v2 = vx * vx + vy * vy + vz * vz
            rv = rx * vx + ry * vy + rz * vz
            f = gm / (c2 * r2 * r)
            radial = 4.0 * gm / r - v2
            ax[k] += f * (radial * rx + 4.0 * rv * vx)
            ay[k] += f * (radial * ry + 4.0 * rv * vy)
            az[k] += f * (radial * rz + 4.0 * rv * vz)

    def _kick(self, h, acc):
        ax, ay, az = acc
        for i, b in enumerate(self.bodies):
            v = b.vel
            v[0] += h * ax[i]
            v[1] += h * ay[i]
            v[2] += h * az[i]

    def _drift(self, h):
        for b in self.bodies:
            p, v = b.pos, b.vel
            p[0] += h * v[0]
            p[1] += h * v[1]
            p[2] += h * v[2]

    # -- stepping ---------------------------------------------------------
    def _step(self, h):
        if self.integrator == "leapfrog":
            if self._acc is None:
                self._acc = self.accelerations()
            self._kick(0.5 * h, self._acc)
            self._drift(h)
            self._acc = self.accelerations()
            self._kick(0.5 * h, self._acc)
        else:
            cs, ds = (_YC, _YD) if self.integrator == "yoshida" else (_Y6C, _Y6D)
            for k in range(len(ds)):
                self._drift(cs[k] * h)
                self._kick(ds[k] * h, self.accelerations())
            self._drift(cs[-1] * h)

    def _check_burn(self, burn):
        """Reject burns that could only fail (or misfire) mid-run."""
        if isinstance(burn.body, int):
            if not 0 <= burn.body < len(self.bodies):
                raise ValueError("burn targets body index %d, but there are "
                                 "%d bodies" % (burn.body, len(self.bodies)))
        elif burn.body not in self._index:
            raise ValueError("burn targets unknown body %r" % (burn.body,))
        if not math.isfinite(burn.t) or burn.t < self.t:
            raise ValueError("burn epoch %r is before the simulation time %g"
                             % (burn.t, self.t))
        if burn.mode not in ("prograde", "vector"):
            raise ValueError("burn mode must be 'prograde' or 'vector'")
        if burn.mode == "vector" and len(burn.dv) != 3:
            raise ValueError("a vector burn needs a 3-component dv")

    def pending_burns(self):
        """Burns that have not fired yet (e.g. scheduled past the run end)."""
        return [b for b in self.burns if b.applied_at is None]

    def _apply_due_burns(self):
        for burn in self.burns:
            if burn.applied_at is None and burn.t <= self.t + 1e-9:
                body = burn.body
                if not isinstance(body, int):
                    body = self._index[body]
                burn.apply(self.bodies[body])
                burn.applied_at = self.t
                self._acc = None

    def step(self, max_h=None):
        """Advance one step of ``dt``, landing exactly on any burn epoch.

        ``max_h`` shortens the step (used to stop exactly at a run's end).
        """
        self._apply_due_burns()
        h = self.dt if max_h is None else min(self.dt, max_h)
        nxt = [b.t for b in self.burns
               if b.applied_at is None and self.t < b.t < self.t + h - 1e-9]
        if nxt:
            h = min(nxt) - self.t
        self._step(h)
        self.t += h
        self.steps += 1
        for pair, best in self._watches.items():
            d = self._distance(*pair)
            if d < best[0]:
                best[0], best[1] = d, self.t
        self._apply_due_burns()

    def run(self, duration, record_every=None, callback=None):
        """Integrate for exactly ``duration`` days (the last step is
        shortened if needed).

        ``callback(sim)`` is called at the start, every ``record_every``
        days (default: every step) and at the final state.
        """
        t_end = self.t + duration
        next_rec = self.t
        last_rec = None
        if callback is not None:
            callback(self)
            last_rec = self.t
            next_rec += record_every or self.dt
        while self.t < t_end - 1e-9:
            self.step(t_end - self.t)
            if callback is not None and self.t >= next_rec - 1e-9:
                callback(self)
                last_rec = self.t
                next_rec += record_every or self.dt
        if callback is not None and last_rec != self.t:
            callback(self)          # always report the final state
        return self

    # -- diagnostics ------------------------------------------------------
    def energy_error(self):
        """Relative energy change since the start.

        When the starting energy is exactly zero (e.g. a lone star at rest
        with test particles, which carry no energy) the absolute change is
        returned instead, since a relative change is undefined.
        """
        change = total_energy(self.bodies) - self.e0
        return change / abs(self.e0) if self.e0 != 0.0 else change

    def momentum_error(self):
        p = linear_momentum(self.bodies)
        scale = sum(b.gm * math.sqrt(sum(c * c for c in b.vel))
                    for b in self.bodies) or 1.0
        return math.sqrt(sum((p[i] - self.p0[i]) ** 2 for i in range(3))) / scale

    def angular_momentum_error(self):
        l1 = angular_momentum(self.bodies)
        n0 = math.sqrt(sum(c * c for c in self.l0)) or 1.0
        return math.sqrt(sum((l1[i] - self.l0[i]) ** 2 for i in range(3))) / n0

    def watch(self, a, b):
        """Track the closest approach between bodies ``a`` and ``b``.

        Checked after every step (including shortened ones); read the
        result with :meth:`closest_approach`.  Returns ``self``.
        """
        ia = a if isinstance(a, int) else self._index[a]
        ib = b if isinstance(b, int) else self._index[b]
        d = self._distance(ia, ib)
        self._watches[(ia, ib)] = [d, self.t]
        return self

    def _distance(self, ia, ib):
        pa, pb = self.bodies[ia].pos, self.bodies[ib].pos
        return math.sqrt((pa[0] - pb[0]) ** 2 + (pa[1] - pb[1]) ** 2
                         + (pa[2] - pb[2]) ** 2)

    def closest_approach(self, a, b):
        """``(distance, time)`` of the closest approach seen so far."""
        ia = a if isinstance(a, int) else self._index[a]
        ib = b if isinstance(b, int) else self._index[b]
        d, t = self._watches[(ia, ib)]
        return d, t

    def reverse(self):
        """Reverse the direction of time by negating every velocity.

        The integrators are time-symmetric, so running forward after
        ``reverse()`` retraces the past: a run of D days ends at the state
        D days *before* the start, with velocities negated (call
        ``reverse()`` again to restore them).  Burns are not reversed.
        """
        for b in self.bodies:
            b.vel = [-c for c in b.vel]
        self._acc = None
        return self

    def body(self, name):
        return self.bodies[self._index[name]]
