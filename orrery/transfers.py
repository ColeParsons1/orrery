"""Interplanetary launch windows from real planet positions.

For every (departure date, time of flight) pair on a grid,
:func:`porkchop` solves Lambert's problem between the departure planet's
position at launch and the target's position at arrival (both from the
embedded mean elements, heliocentric J2000 ecliptic) and records the
hyperbolic excess speeds:

* ``vinf_dep`` - departure speed relative to the launch planet; the launch
  energy is ``C3 = vinf_dep**2`` (km^2/s^2);
* ``vinf_arr`` - arrival speed relative to the target.

:func:`porkchop_svg` draws the classic "porkchop plot" of C3 as a
heat-map with the minimum marked.
"""

import math
from datetime import timedelta

from . import bodies as B
from . import kepler

__all__ = ["porkchop", "best", "porkchop_svg"]

KMS = B.AU_KM / 86400.0


def _vinf(v_sc, v_planet):
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(v_sc, v_planet))) * KMS


def porkchop(origin, target, depart_start, depart_days, tof_min, tof_max,
             step_days=5.0, tof_step=None):
    """Grid of Lambert transfers; returns a dict with axes and cells.

    ``cells[i][j]`` is ``None`` where no transfer exists, else a dict with
    ``c3`` (km^2/s^2), ``vinf_dep``/``vinf_arr`` (km/s), ``depart``,
    ``arrive`` (datetimes) and ``tof`` (days).
    """
    if origin == target:
        raise ValueError("origin and target must differ")
    for name in (origin, target):
        if name not in B.PLANETS:
            raise ValueError("unknown planet %r" % name)
    if depart_days < 0 or tof_min <= 0 or tof_max < tof_min or step_days <= 0:
        raise ValueError("bad window: need depart_days >= 0, "
                         "0 < tof_min <= tof_max and step_days > 0")
    tof_step = tof_step or step_days
    departs = [depart_start + timedelta(days=k * step_days)
               for k in range(int(depart_days // step_days) + 1)]
    tofs = [tof_min + k * tof_step
            for k in range(int((tof_max - tof_min) // tof_step) + 1)]
    cells = []
    for dep in departs:
        r1, vp1 = B.planet_heliocentric(origin, dep)
        row = []
        for tof in tofs:
            arr = dep + timedelta(days=tof)
            r2, vp2 = B.planet_heliocentric(target, arr)
            try:
                v1, v2 = kepler.lambert(r1, r2, tof, B.GM_SUN)
            except ValueError:
                row.append(None)
                continue
            vd, va = _vinf(v1, vp1), _vinf(v2, vp2)
            row.append({"c3": vd * vd, "vinf_dep": vd, "vinf_arr": va,
                        "depart": dep, "arrive": arr, "tof": tof})
        cells.append(row)
    return {"origin": origin, "target": target, "departs": departs,
            "tofs": tofs, "cells": cells}


def best(grid, key="c3"):
    """The cell minimising ``key`` (``"c3"``, ``"vinf_arr"`` or ``"total"``,
    the sum of departure and arrival excess speeds)."""
    def score(c):
        return c["vinf_dep"] + c["vinf_arr"] if key == "total" else c[key]
    found = [c for row in grid["cells"] for c in row if c is not None]
    return min(found, key=score) if found else None


def porkchop_svg(grid, c3_max=None, cell=6):
    """SVG heat-map of C3 over departure date (x) and time of flight (y)."""
    cells = grid["cells"]
    nx, ny = len(cells), len(grid["tofs"])
    low = best(grid)
    c3_min = low["c3"] if low else 0.0
    c3_max = c3_max or c3_min * 4.0 or 1.0
    left, top, bottom = 60, 30, 46
    w, h = left + nx * cell + 50, top + ny * cell + bottom
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
           'viewBox="0 0 %d %d" font-family="system-ui, sans-serif" '
           'font-size="11">' % (w, h, w, h),
           '<rect width="%d" height="%d" fill="#0a0d16"/>' % (w, h),
           '<text x="%d" y="18" fill="#d6dcea" font-size="13">%s to %s: launch '
           'energy C3 (km&#178;/s&#178;), minimum %.1f</text>'
           % (left, grid["origin"], grid["target"], c3_min)]
    for i, row in enumerate(cells):
        for j, c in enumerate(row):
            if c is None or c["c3"] > c3_max:
                continue
            f = (c["c3"] - c3_min) / max(c3_max - c3_min, 1e-9)
            # yellow (cheap) -> red -> dark purple (expensive)
            r = int(255 - 120 * f)
            g = int(220 * (1 - f) ** 1.5)
            b = int(60 + 90 * f)
            out.append('<rect x="%d" y="%d" width="%d" height="%d" '
                       'fill="rgb(%d,%d,%d)"/>'
                       % (left + i * cell, top + (ny - 1 - j) * cell, cell,
                          cell, r, g, b))
    if low:
        i = grid["departs"].index(low["depart"])
        j = grid["tofs"].index(low["tof"])
        out.append('<circle cx="%.1f" cy="%.1f" r="5" fill="none" '
                   'stroke="#ffffff" stroke-width="1.5"/>'
                   % (left + (i + 0.5) * cell, top + (ny - 1 - j + 0.5) * cell))
    for i in range(0, nx, max(1, nx // 4)):
        out.append('<text x="%d" y="%d" fill="#8a93ab" text-anchor="middle">'
                   '%s</text>' % (left + (i + 0.5) * cell, top + ny * cell + 16,
                                  grid["departs"][i].strftime("%Y-%m-%d")))
    for j in range(0, ny, max(1, ny // 6)):
        out.append('<text x="%d" y="%d" fill="#8a93ab" text-anchor="end">'
                   '%g d</text>' % (left - 6, top + (ny - 1 - j + 0.5) * cell + 4,
                                    grid["tofs"][j]))
    out.append('<text x="%d" y="%d" fill="#8a93ab">departure date &#8594;   '
               '(time of flight &#8593;)</text>' % (left, h - 8))
    out.append("</svg>")
    return "\n".join(out) + "\n"
