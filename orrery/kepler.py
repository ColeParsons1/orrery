"""Analytic two-body (Kepler) motion.

Converts between Cartesian state vectors and classical orbital elements
and propagates elliptic orbits exactly by solving Kepler's equation.  It
is the reference solution the N-body integrator is tested against, and the
engine that turns tabulated planetary elements into initial states.

Angles are in radians, lengths in AU, time in days, ``mu`` in AU^3/day^2.
"""

import math

__all__ = [
    "solve_kepler",
    "elements_to_state",
    "state_to_elements",
    "propagate",
    "period",
    "vis_viva",
    "hohmann",
    "lambert",
]

TWO_PI = 2.0 * math.pi


def solve_kepler(mean_anomaly, e, tol=1e-14, max_iter=60):
    """Solve ``E - e sin E = M`` for the eccentric anomaly ``E`` (e < 1).

    Newton iteration from a starting guess that converges for every
    eccentricity below one.
    """
    if not 0.0 <= e < 1.0:
        raise ValueError("solve_kepler handles elliptic orbits (0 <= e < 1)")
    m = math.fmod(mean_anomaly, TWO_PI)
    if m < -math.pi:
        m += TWO_PI
    elif m > math.pi:
        m -= TWO_PI
    ecc = m if e < 0.8 else math.copysign(math.pi, m)
    for _ in range(max_iter):
        f = ecc - e * math.sin(ecc) - m
        step = f / (1.0 - e * math.cos(ecc))
        ecc -= step
        if abs(step) < tol:
            break
    return ecc


def _rotate(xp, yp, inc, node, argp):
    """Rotate a perifocal-plane vector into the reference frame."""
    cw, sw = math.cos(argp), math.sin(argp)
    cn, sn = math.cos(node), math.sin(node)
    ci, si = math.cos(inc), math.sin(inc)
    x = (cw * cn - sw * sn * ci) * xp + (-sw * cn - cw * sn * ci) * yp
    y = (cw * sn + sw * cn * ci) * xp + (-sw * sn + cw * cn * ci) * yp
    z = (sw * si) * xp + (cw * si) * yp
    return [x, y, z]


def elements_to_state(a, e, inc, node, argp, mean_anomaly, mu):
    """Classical elements -> position and velocity (lists of 3 floats)."""
    ecc = solve_kepler(mean_anomaly, e)
    cos_e, sin_e = math.cos(ecc), math.sin(ecc)
    b = a * math.sqrt(1.0 - e * e)
    xp = a * (cos_e - e)
    yp = b * sin_e
    r = a * (1.0 - e * cos_e)
    n = math.sqrt(mu / a ** 3)
    vxp = -a * n * sin_e * a / r
    vyp = b * n * cos_e * a / r
    return (_rotate(xp, yp, inc, node, argp),
            _rotate(vxp, vyp, inc, node, argp))


def _cross(u, v):
    return [u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0]]


def _dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def _norm(u):
    return math.sqrt(_dot(u, u))


def state_to_elements(r, v, mu):
    """Position/velocity -> dict of classical elements (elliptic orbits).

    Keys: ``a, e, inc, node, argp, M`` (radians), ``period`` (days) and
    ``energy`` (specific orbital energy).  Undefined angles of circular or
    equatorial orbits are set to zero by convention.
    """
    rn = _norm(r)
    v2 = _dot(v, v)
    energy = 0.5 * v2 - mu / rn
    if energy >= 0.0:
        raise ValueError("orbit is not bound (energy >= 0)")
    a = -mu / (2.0 * energy)
    h = _cross(r, v)
    hn = _norm(h)
    evec = [(v2 - mu / rn) * r[i] / mu - _dot(r, v) * v[i] / mu
            for i in range(3)]
    e = _norm(evec)
    inc = math.acos(max(-1.0, min(1.0, h[2] / hn)))
    nvec = [-h[1], h[0], 0.0]
    nn = _norm(nvec)
    node = math.atan2(nvec[1], nvec[0]) % TWO_PI if nn > 1e-12 else 0.0
    if e > 1e-10:
        if nn > 1e-12:
            argp = math.acos(max(-1.0, min(1.0, _dot(nvec, evec) / (nn * e))))
            if evec[2] < 0.0:
                argp = TWO_PI - argp
        else:
            argp = math.atan2(evec[1], evec[0]) % TWO_PI
            if h[2] < 0.0:
                argp = (TWO_PI - argp) % TWO_PI
        cos_nu = max(-1.0, min(1.0, _dot(evec, r) / (e * rn)))
        nu = math.acos(cos_nu)
        if _dot(r, v) < 0.0:
            nu = TWO_PI - nu
    else:
        # Circular: measure the anomaly from the node (or the x axis).
        argp = 0.0
        ref = nvec if nn > 1e-12 else [1.0, 0.0, 0.0]
        refn = _norm(ref)
        cos_nu = max(-1.0, min(1.0, _dot(ref, r) / (refn * rn)))
        nu = math.acos(cos_nu)
        if _dot(_cross(ref, r), h) < 0.0:
            nu = TWO_PI - nu
    ecc_anom = 2.0 * math.atan2(math.sqrt(1.0 - e) * math.sin(nu / 2.0),
                                math.sqrt(1.0 + e) * math.cos(nu / 2.0))
    mean = (ecc_anom - e * math.sin(ecc_anom)) % TWO_PI
    return {"a": a, "e": e, "inc": inc, "node": node, "argp": argp,
            "M": mean, "period": TWO_PI * math.sqrt(a ** 3 / mu),
            "energy": energy}


def propagate(r, v, mu, dt):
    """Advance a bound two-body state by ``dt`` days analytically."""
    el = state_to_elements(r, v, mu)
    n = math.sqrt(mu / el["a"] ** 3)
    return elements_to_state(el["a"], el["e"], el["inc"], el["node"],
                             el["argp"], el["M"] + n * dt, mu)


def period(a, mu):
    """Orbital period (days) for semi-major axis ``a``."""
    return TWO_PI * math.sqrt(a ** 3 / mu)


def vis_viva(r, a, mu):
    """Orbital speed at radius ``r`` on an orbit of semi-major axis ``a``."""
    return math.sqrt(mu * (2.0 / r - 1.0 / a))


def hohmann(r1, r2, mu):
    """Hohmann transfer between circular coplanar orbits.

    Returns a dict with the two burn magnitudes ``dv1``, ``dv2`` (AU/day,
    positive = prograde), the transfer time ``t_transfer`` (days) and the
    ``phase`` angle (radians) the target must lead the departure point by
    at launch.
    """
    a_t = 0.5 * (r1 + r2)
    v1 = math.sqrt(mu / r1)
    v2 = math.sqrt(mu / r2)
    dv1 = vis_viva(r1, a_t, mu) - v1
    dv2 = v2 - vis_viva(r2, a_t, mu)
    t = 0.5 * period(a_t, mu)
    phase = math.pi - t * math.sqrt(mu / r2 ** 3)
    return {"dv1": dv1, "dv2": dv2, "t_transfer": t, "phase": phase,
            "a_transfer": a_t}


def _stumpff_c(z):
    if z > 1e-8:
        return (1.0 - math.cos(math.sqrt(z))) / z
    if z < -1e-8:
        return (math.cosh(math.sqrt(-z)) - 1.0) / (-z)
    return 0.5 - z / 24.0 + z * z / 720.0


def _stumpff_s(z):
    if z > 1e-8:
        sz = math.sqrt(z)
        return (sz - math.sin(sz)) / (sz ** 3)
    if z < -1e-8:
        sz = math.sqrt(-z)
        return (math.sinh(sz) - sz) / (sz ** 3)
    return 1.0 / 6.0 - z / 120.0 + z * z / 5040.0


def lambert(r1, r2, tof, mu, prograde=True):
    """Solve Lambert's problem: the orbit from ``r1`` to ``r2`` in ``tof``.

    Universal-variable formulation (Bate, Mueller & White; Curtis alg. 5.2)
    for the zero-revolution transfer.  ``prograde`` picks the transfer
    whose angular momentum points along +z (the short or long way round
    accordingly).  Returns ``(v1, v2)``, the velocities at departure and
    arrival; works for elliptic, parabolic and hyperbolic transfers.
    Raises ``ValueError`` for a non-positive time of flight or for
    collinear position vectors, where the transfer plane is undefined.
    """
    if not tof > 0.0:
        raise ValueError("time of flight must be positive")
    n1, n2 = _norm(r1), _norm(r2)
    cross = _cross(r1, r2)
    cos_dnu = max(-1.0, min(1.0, _dot(r1, r2) / (n1 * n2)))
    dnu = math.acos(cos_dnu)
    if (cross[2] < 0.0) == prograde:
        dnu = TWO_PI - dnu
    if math.sin(dnu) ** 2 < 1e-14:
        raise ValueError("r1 and r2 are collinear: transfer plane undefined")
    big_a = math.sin(dnu) * math.sqrt(n1 * n2 / (1.0 - math.cos(dnu)))

    def y_of(z):
        return n1 + n2 + big_a * (z * _stumpff_s(z) - 1.0) / math.sqrt(_stumpff_c(z))

    def tof_of(z):
        y = y_of(z)
        if y < 0.0:
            return None
        x = math.sqrt(y / _stumpff_c(z))
        return (x ** 3 * _stumpff_s(z) + big_a * math.sqrt(y)) / math.sqrt(mu)

    # Bracket the root in z: time of flight grows monotonically with z on
    # the zero-revolution branch, which ends at z = (2 pi)^2.
    lo = -4.0 * math.pi ** 2
    while tof_of(lo) is not None and tof_of(lo) > tof:
        lo *= 2.0
        if lo < -1e8:
            raise ValueError("no transfer found (time of flight too short)")
    while tof_of(lo) is None:     # y < 0: move right into the valid region
        lo = lo / 2.0 if lo < -1e-6 else lo + 0.1
    hi = TWO_PI ** 2 - 1e-9
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        t_mid = tof_of(mid)
        if t_mid is None or t_mid < tof:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-13 * max(1.0, abs(mid)):
            break
    z = 0.5 * (lo + hi)
    y = y_of(z)
    f = 1.0 - y / n1
    g = big_a * math.sqrt(y / mu)
    gdot = 1.0 - y / n2
    v1 = [(r2[i] - f * r1[i]) / g for i in range(3)]
    v2 = [(gdot * r2[i] - r1[i]) / g for i in range(3)]
    return v1, v2
