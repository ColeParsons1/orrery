"""Embedded solar-system data and date -> state conversion.

Planetary orbits use the JPL "Keplerian elements for approximate
positions of the major planets" (Standish), valid 1800-2050: J2000 mean
elements plus linear rates per Julian century, referred to the J2000
ecliptic and equinox.  The "Earth" entry is the Earth-Moon barycentre; the
Moon is added from its mean geocentric elements and Earth and Moon are
split about their barycentre by mass.

Gravitational parameters come from the IAU / DE-series mass ratios.
Units: AU, days, GM in AU^3/day^2.
"""

import math
from datetime import datetime, timezone

from . import kepler

__all__ = [
    "GM_SUN", "BODIES", "PLANETS", "COLORS", "Body",
    "julian_date", "planet_heliocentric", "moon_geocentric", "semi_major_axis",
    "solar_system",
]

# Gaussian gravitational constant squared: GM of the Sun in AU^3/day^2.
K_GAUSS = 0.01720209895
GM_SUN = K_GAUSS ** 2
AU_KM = 149597870.7
J2000 = 2451545.0

# Sun / body mass ratios (DE405 / IAU 2009).
_MASS_RATIO = {
    "Mercury": 6023600.0,
    "Venus": 408523.71,
    "Earth": 332946.0487,
    "Mars": 3098708.0,
    "Jupiter": 1047.3486,
    "Saturn": 3497.898,
    "Uranus": 22902.98,
    "Neptune": 19412.24,
}
EARTH_MOON_RATIO = 81.30056

GM = {name: GM_SUN / ratio for name, ratio in _MASS_RATIO.items()}
GM["Moon"] = GM["Earth"] / EARTH_MOON_RATIO
GM["Sun"] = GM_SUN

# name: ((a, e, I, L, long.peri, long.node), (rates per century))
# a in AU, angles in degrees.
_ELEMENTS = {
    "Mercury": ((0.38709927, 0.20563593, 7.00497902, 252.25032350, 77.45779628, 48.33076593),
                (0.00000037, 0.00001906, -0.00594749, 149472.67411175, 0.16047689, -0.12534081)),
    "Venus": ((0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255),
              (0.00000390, -0.00004107, -0.00078890, 58517.81538729, 0.00268329, -0.27769418)),
    "Earth": ((1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0),
              (0.00000562, -0.00004392, -0.01294668, 35999.37244981, 0.32327364, 0.0)),
    "Mars": ((1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891),
             (0.00001847, 0.00007882, -0.00813131, 19140.30268499, 0.44441088, -0.29257343)),
    "Jupiter": ((5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909),
                (-0.00011607, -0.00013253, -0.00183714, 3034.74612775, 0.21252668, 0.20469106)),
    "Saturn": ((9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448),
               (-0.00125060, -0.00050991, 0.00193609, 1222.49362201, -0.41897216, -0.28867794)),
    "Uranus": ((19.18916464, 0.04725744, 0.77263783, 313.23810451, 170.95427630, 74.01692503),
               (-0.00196176, -0.00004397, -0.00242939, 428.48202785, 0.40805281, 0.04240589)),
    "Neptune": ((30.06992276, 0.00859048, 1.77004347, -55.12002969, 44.96476227, 131.78422574),
                (0.00026291, 0.00005105, 0.00035372, 218.45945325, -0.32241464, -0.00508664)),
}

PLANETS = ("Mercury", "Venus", "Earth", "Mars",
           "Jupiter", "Saturn", "Uranus", "Neptune")
BODIES = ("Sun",) + PLANETS + ("Moon",)

COLORS = {
    "Sun": "#ffd25e", "Mercury": "#a9a39a", "Venus": "#e8cf8f",
    "Earth": "#4f9bff", "Moon": "#cfd6e0", "Mars": "#e2603c",
    "Jupiter": "#d9a66c", "Saturn": "#e6cf86", "Uranus": "#8fd8e6",
    "Neptune": "#5a78ff",
}

# Mean geocentric lunar elements, ecliptic of J2000 (Meeus / Simon et al.).
_MOON_A_KM = 384400.0
_MOON_E = 0.0549
_MOON_I = 5.145


class Body:
    """A point mass: name, GM, position and velocity (lists of 3 floats)."""

    __slots__ = ("name", "gm", "pos", "vel", "color")

    def __init__(self, name, gm, pos, vel, color="#ffffff"):
        self.name = name
        self.gm = float(gm)
        self.pos = [float(c) for c in pos]
        self.vel = [float(c) for c in vel]
        self.color = color

    def __repr__(self):
        return "Body(%r, gm=%.3e, pos=%r)" % (self.name, self.gm, self.pos)


def julian_date(dt):
    """Julian Date of a datetime (naive = UTC; aware converted to UTC)."""
    if dt.tzinfo is not None:
        dt = dt.astimezone(timezone.utc).replace(tzinfo=None)
    a = (14 - dt.month) // 12
    y = dt.year + 4800 - a
    m = dt.month + 12 * a - 3
    jdn = (dt.day + (153 * m + 2) // 5 + 365 * y + y // 4 - y // 100
           + y // 400 - 32045)
    frac = (dt.hour + dt.minute / 60.0 + dt.second / 3600.0) / 24.0
    return jdn - 0.5 + frac


def _as_jd(when):
    if isinstance(when, datetime):
        return julian_date(when)
    return float(when)


def planet_heliocentric(name, when):
    """Heliocentric ecliptic (pos, vel) of a planet from its mean elements.

    ``when`` is a datetime or a Julian Date.  For "Earth" this is the
    Earth-Moon barycentre.
    """
    base, rate = _ELEMENTS[name]
    t = (_as_jd(when) - J2000) / 36525.0
    a, e, inc, big_l, varpi, node = [b + r * t for b, r in zip(base, rate)]
    mu = GM_SUN + GM[name] + (GM["Moon"] if name == "Earth" else 0.0)
    return kepler.elements_to_state(
        a, e, math.radians(inc), math.radians(node),
        math.radians(varpi - node), math.radians(big_l - varpi), mu)


def semi_major_axis(name):
    """J2000 mean semi-major axis (AU) of a planet from the embedded table."""
    try:
        return _ELEMENTS[name][0][0]
    except KeyError:
        raise ValueError("unknown planet %r" % name)


def moon_geocentric(when):
    """Geocentric ecliptic (pos, vel) of the Moon from mean elements."""
    t = (_as_jd(when) - J2000) / 36525.0
    big_l = 218.3164477 + 481267.88123421 * t      # mean longitude
    varpi = 83.3532465 + 4069.0137287 * t          # longitude of perigee
    node = 125.0445479 - 1934.1362891 * t          # ascending node
    mu = GM["Earth"] + GM["Moon"]
    return kepler.elements_to_state(
        _MOON_A_KM / AU_KM, _MOON_E, math.radians(_MOON_I),
        math.radians(node), math.radians(varpi - node),
        math.radians(big_l - varpi), mu)


def solar_system(when, names=BODIES, barycentric=True):
    """List of :class:`Body` for the requested bodies at a date.

    The Sun starts at the origin; with ``barycentric`` the whole system is
    shifted so the centre of mass is at rest at the origin (removing the
    slow drift a heliocentric start would otherwise show).
    """
    names = list(names)
    bodies = []
    emb = None
    if "Earth" in names or "Moon" in names:
        emb = planet_heliocentric("Earth", when)
        mr, mv = moon_geocentric(when)
        f_moon = GM["Moon"] / (GM["Earth"] + GM["Moon"])
        f_earth = 1.0 - f_moon
    for name in names:
        if name == "Sun":
            pos, vel = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
        elif name == "Earth":
            if "Moon" in names:
                pos = [emb[0][i] - f_moon * mr[i] for i in range(3)]
                vel = [emb[1][i] - f_moon * mv[i] for i in range(3)]
            else:
                pos, vel = emb
        elif name == "Moon":
            pos = [emb[0][i] + f_earth * mr[i] for i in range(3)]
            vel = [emb[1][i] + f_earth * mv[i] for i in range(3)]
        elif name in _ELEMENTS:
            pos, vel = planet_heliocentric(name, when)
        else:
            raise ValueError("unknown body %r" % name)
        gm = GM[name]
        if name == "Earth" and "Moon" not in names:
            gm += GM["Moon"]
        bodies.append(Body(name, gm, pos, vel, COLORS.get(name, "#ffffff")))
    if barycentric:
        recentre(bodies)
    return bodies


def recentre(bodies):
    """Shift positions and velocities so the centre of mass is at rest."""
    total = sum(b.gm for b in bodies)
    if total <= 0.0:
        return bodies
    for i in range(3):
        cp = sum(b.gm * b.pos[i] for b in bodies) / total
        cv = sum(b.gm * b.vel[i] for b in bodies) / total
        for b in bodies:
            b.pos[i] -= cp
            b.vel[i] -= cv
    return bodies
