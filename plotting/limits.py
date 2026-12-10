"""The excluded regions of the paper's planes, read from their chi^2 grids as the paper reads them.

The reading, mass column by mass column, at 95% C.L.:

* Delta chi^2 from the column's lowest chi^2, or from the fit without a new interaction where that is lower;
  a coupling is disfavored where Delta chi^2 >= 3.84 (one parameter, the coupling, at fixed mass);
* upper limits only: where the data prefer an effect at a mass (the column's lowest chi^2 lies below the one without
  a new interaction), no coupling below the column's best-fit coupling is counted as excluded (excluding smaller
  couplings would claim a detection, not a limit);
* isolated specks, excluded regions of at most three grid points, none above Delta chi^2 = 5, are not excluded
  (they flip with the sampling);
* the crossings are interpolated in log10 g between the grid's couplings by a monotone cubic (PCHIP), and the field
  that the figures contour is the signed distance to the nearest crossing, so that contouring joins each crossing to
  the next mass's with a straight line.

The ultralight planes are drawn without their thin excluded bands (:func:`thin_bands`); ``data/limits.json`` lists
them under ``thin_bands_not_shown``. A model's ultralight and MeV planes are joined into one field
(:func:`joined`), and columns are added between masses one decade apart along lines of constant g/M where the
exclusion moves that way (:func:`along_ratio`).
"""

from __future__ import annotations

from typing import List, Tuple

import numpy as np

D = 1.5          # decades: the signed distance to the 95% C.L. edge is clipped here
STEP = 0.005     # decades: the coupling resolution of the field
THRESHOLD = 3.84


def curve(G, x, y):
    """Delta chi^2 at G (log10 g) from samples (x, y): a monotone cubic (PCHIP), the end values held outside the
    samples; repeated x keep their first (smallest y) value; straight lines with fewer than three samples."""
    x, y = np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64)
    o = np.lexsort((y, x))
    x, y = x[o], y[o]
    keep = np.r_[True, np.diff(x) > 0]
    x, y = x[keep], y[keep]
    if len(x) < 3:
        return np.interp(G, x, y)
    from scipy.interpolate import PchipInterpolator
    return PchipInterpolator(x, y, extrapolate=False)(np.clip(G, x[0], x[-1]))


def signed(G, excl):
    """Signed distance in log10 g from each G to the nearest edge of the excluded set (+ inside), clipped at +-D."""
    edges = 0.5 * (G[1:] + G[:-1])[excl[1:] != excl[:-1]]
    if len(edges) == 0:
        dist = np.full(len(G), D)
    else:
        k = np.clip(np.searchsorted(edges, G), 1, len(edges))
        dist = np.minimum(abs(G - edges[k - 1]), abs(G - edges[np.minimum(k, len(edges) - 1)]))
    return np.where(excl, 1.0, -1.0) * np.minimum(dist, D)


def field(plane: dict):
    """The excluded region of one plane, as a field to contour.

    Args:
        plane: A chi^2 grid, as :func:`plotting.data.plane` returns it.

    Returns:
        ``(log10 m columns, log10 g, field [g, m], sampled [g, m])``: the field is the signed distance to the 95% C.L.
        edge, positive inside the excluded region; ``sampled`` marks where a column holds samples.
    """
    from scipy import ndimage
    lx = np.asarray(plane["log10_mass_eV"], dtype=float)
    ly = np.asarray(plane["log10_coupling"], dtype=float)
    G = np.arange(ly[0], ly[-1] + STEP / 2, STEP)
    chi = np.array([[np.nan if v is None else v for v in row] for row in plane["chi2"]], dtype=float)
    chi0 = chi.copy()
    sm = plane.get("chi2_no_new_interaction")
    # each column read from its own minimum, or from the fit without a new interaction where that lies lower (a
    # column whose couplings all have an effect does not reach the no-effect limit, which belongs to every column)
    cmin = np.nanmin(chi, axis=1, keepdims=True)
    if sm is not None:
        cmin = np.fmin(cmin, float(sm))
    d = chi - cmin
    lab, n = ndimage.label(d >= THRESHOLD)
    for k in range(1, n + 1):
        sel = lab == k
        if sel.sum() <= 3 and np.nanmax(d[sel]) < 5.0:
            chi[sel] = np.nan                                   # a speck: shown as allowed below
    cols = {i: [(float(ly[j]), float(chi[i, j])) for j in range(len(ly)) if np.isfinite(chi[i, j])]
            for i in range(len(lx))}
    if sm is None:
        left_out = {i for i in range(len(lx)) if not abs(chi0[i, 0] - np.nanmedian(chi0[:, 0])) < 0.3}
    else:
        left_out = set()
    S, cov = {}, {}
    for i, pts in cols.items():
        if i in left_out or not pts:
            continue
        specks = [(float(ly[j]), 0.0) for j in range(len(ly)) if np.isnan(chi[i, j]) and np.isfinite(d[i, j])]
        pts.sort()
        g = np.array([p[0] for p in pts])
        c = np.array([p[1] for p in pts])
        cmin = min(c.min(), np.nanmin(chi0[i]))
        prefers = True
        if sm is not None and float(sm) < cmin:
            # the no-effect limit lies below every sampled coupling: read from it, and what is excluded below the
            # lowest allowed coupling stays excluded (worse than no effect at all)
            cmin, prefers = float(sm), False
        dc = c - cmin
        ok = dc < THRESHOLD
        if ok.any() and prefers:
            dc[:int(np.argmin(c))] = 0.0                        # below the best-fit coupling: not an exclusion
        pts = sorted(list(zip(g, dc)) + specks)
        S[i] = signed(G, curve(G, [p[0] for p in pts], [p[1] for p in pts]) >= THRESHOLD)
        cov[lx[i]] = np.ones(len(G), bool)
    xs = {lx[i]: S.get(i) for i in range(len(lx))}              # None: left out
    lxs = np.array(sorted(xs))
    F = np.ma.masked_invalid(np.array([xs[v] if xs[v] is not None else np.full(len(G), np.nan) for v in lxs]).T)
    C = np.array([cov.get(v, np.zeros(len(G), bool)) for v in lxs]).T
    return lxs, G, F, C


def thin_bands(lx, G, F, C, r=0.4, link=0.6, step=0.05, area=3.0) -> Tuple[np.ma.MaskedArray, List[np.ndarray]]:
    """The thin excluded bands of a plane, taken out of its field.

    Thin: no disk of radius r decades (in log m and log g alike) fits inside it. The excluded set is rasterized every
    `step` decades and opened with that disk; what the opening removes is thin, and so is what it leaves in patches
    smaller than `area` square decades that do not reach the top of the grid. Per mass, a thin excluded run of
    couplings is taken out of the field and, where the column was sampled there (C), becomes a node; nodes of
    neighbouring masses whose runs overlap within `link` decades are joined into ribbons.

    Returns:
        ``(the field without the bands, [(log m, lower log g, upper log g) ribbons])``.
    """
    from scipy import ndimage
    # rasterized between masses as the figures draw the regions (along_ratio: along constant g/M where that is how
    # they move); interpolated at fixed g instead, a thin band along constant g/M would join the region above it
    # between masses a decade apart
    xa, _, Fa = along_ratio(lx, G, F)
    Fa = Fa.filled(np.nan)
    xr = np.arange(lx[0], lx[-1] + step / 2, step)
    rows = np.arange(0, len(G), int(round(step / STEP)))
    R = np.zeros((len(rows), len(xr)), bool)
    for a_, gi in enumerate(rows):
        ok = np.isfinite(Fa[gi])
        if ok.sum() > 1:
            R[a_] = np.interp(xr, xa[ok], Fa[gi][ok]) > 0
    pad = int(np.ceil(r / step))
    yy, xx = np.mgrid[-pad:pad + 1, -pad:pad + 1]
    thick = ndimage.binary_opening(np.pad(R, pad, mode="edge"), structure=xx ** 2 + yy ** 2 <= pad ** 2)[pad:-pad,
                                                                                                         pad:-pad]
    lab, n = ndimage.label(thick)
    areas = ndimage.sum(thick, lab, range(1, n + 1)) * step ** 2
    top = set(lab[-1][lab[-1] > 0])
    thick = np.isin(lab, [k + 1 for k in range(n) if areas[k] >= area or k + 1 in top])
    Fs = F.copy()
    nodes = []
    for k in range(len(lx)):
        ex = np.asarray(F[:, k].filled(-1.0)) > 0
        edges = np.flatnonzero(np.diff(np.r_[False, ex, False].astype(int)))
        kr = int(round((lx[k] - lx[0]) / step))
        col = []
        for i0, i1 in zip(edges[::2], edges[1::2] - 1):
            rr = np.flatnonzero((G[rows] >= G[i0]) & (G[rows] <= G[i1]))
            if len(rr) and thick[rr, kr].any():
                continue                                         # part of a region: kept
            Fs[i0:i1 + 1, k] = -STEP
            sel = np.arange(i0, i1 + 1)[C[i0:i1 + 1, k]]
            if len(sel):
                if col and G[sel[0]] - col[-1][1] < 0.2:
                    col[-1] = (col[-1][0], G[sel[-1]])
                else:
                    col.append((G[sel[0]], G[sel[-1]]))
        nodes.append(col)
    done, active = [], []
    for k, col in enumerate(nodes):
        used, keep = set(), []
        for ch in active:
            lo, hi = ch["last"]
            cand = [nd for nd in col if nd not in used and nd[0] <= hi + link and nd[1] >= lo - link]
            if cand:
                nd = min(cand, key=lambda q: abs(q[0] + q[1] - lo - hi))
                used.add(nd)
                ch["pts"].append((lx[k], nd[0], nd[1]))
                ch["last"] = nd
                keep.append(ch)
            elif C[(G >= lo - link) & (G <= hi + link), k].all():
                done.append(ch["pts"])                           # sampled here and no band: it ends
            else:
                keep.append(ch)                                  # not sampled here: carry on
        active = keep + [dict(pts=[(lx[k], nd[0], nd[1])], last=nd) for nd in col if nd not in used]
    return Fs, [np.array(p) for p in done + [ch["pts"] for ch in active] if len(p) > 1]


def joined(ul: dict, mev: dict, dg=None):
    """One field for a model's ultralight and MeV planes, on a common coupling grid of step dg (the ultralight plane's
    own step by default): the ultralight plane without its thin bands, then the MeV plane from its lowest mass up.
    Each column's signed distance is linear in log10 g between the grid's couplings; below a plane's smallest coupling
    the column is allowed (no effect there), above its largest one it keeps its top value.

    Returns:
        ``(log10 m, log10 g, field)``.
    """
    lu, Gu, Fu, Cu = field(ul)
    Fu, _ = thin_bands(lu, Gu, Fu, Cu)
    lm, Gm, Fm, _ = field(mev)
    G = Gu if dg is None else np.arange(Gu[0], Gu[-1] + dg / 2, dg)

    def regrid(Gs, F, k):
        c = F[:, k].filled(np.nan)
        return np.interp(G, Gs, c, left=-D, right=c[-1])
    keep = lu < lm[0] - 1e-9
    cols = [regrid(Gu, Fu, k) for k in range(len(lu)) if keep[k]] + [regrid(Gm, Fm, k) for k in range(len(lm))]
    return np.r_[lu[keep], lm], G, np.ma.masked_invalid(np.array(cols).T)


def along_ratio(lx, G, F, n=12):
    """Columns added between masses one decade apart, interpolated along lines of constant g/M (slope 1 in log-log)
    instead of constant g where that is how the exclusion moves from one mass to the next: per pair of masses, the
    direction whose shift leaves fewer couplings changing between excluded and allowed. Where the plane depends on
    g/M only, the added columns are exact, and thin regions along constant g/M do not break into islands between the
    decade-spaced masses. Needs G in steps that divide one decade."""
    Fn = F.filled(np.nan) if np.ma.isMaskedArray(F) else np.asarray(F, dtype=float)
    s = int(round(1.0 / (G[1] - G[0])))
    xs, cols = [], []
    for k in range(len(lx)):
        xs.append(lx[k])
        cols.append(Fn[:, k])
        if k + 1 == len(lx) or not np.isclose(lx[k + 1] - lx[k], 1.0):
            continue
        a, b = Fn[:-s, k], Fn[s:, k + 1]
        ok = ~np.isnan(a) & ~np.isnan(b)
        diag = np.sum(ok & ((a > 0) != (b > 0)))
        a2, b2 = Fn[:, k], Fn[:, k + 1]
        ok2 = ~np.isnan(a2) & ~np.isnan(b2)
        flat = np.sum(ok2 & ((a2 > 0) != (b2 > 0)))
        if diag >= flat:
            continue
        for t in np.arange(1, n) / n:
            u = np.interp(G - t, G, Fn[:, k], left=np.nan, right=np.nan)
            v = np.interp(G + 1 - t, G, Fn[:, k + 1], left=np.nan, right=np.nan)
            xs.append(lx[k] + t)
            cols.append(np.where(np.isnan(u), v, np.where(np.isnan(v), u, (1 - t) * u + t * v)))
    o = np.argsort(xs)
    return np.array(xs)[o], G, np.ma.masked_invalid(np.array(cols)[o].T)


def draw(ax, lx, G, F, color, fill, lw=1.8, ribbons=()):
    """A data set's excluded region: an opaque fill (draw the largest region first) and its edge in `color`;
    optional ribbons (thin_bands) likewise."""
    ax.contourf(lx, G, F, levels=[0, 2 * D], colors=[fill], zorder=1)
    ax.contour(lx, G, F, levels=[0], colors=[color], linewidths=lw, zorder=5)
    for r in ribbons:
        xs, ys = np.r_[r[:, 0], r[::-1, 0], r[0, 0]], np.r_[r[:, 2], r[::-1, 1], r[0, 2]]
        ax.fill(xs, ys, color=fill, lw=0, zorder=1)
        ax.plot(xs, ys, color=color, lw=0.6 * lw, zorder=5)


def not_modelled_lines(plane: dict) -> dict:
    """The lines above which the plane makes no claim: {'not_perturbative' | 'longitudinal_left_out': {'slope',
    'intercept', ...}}, lines log10 g = slope log10 M + intercept; empty without any."""
    return plane.get("not_modelled") or {}


def hatched_line(lines: dict):
    """(slope, intercept) of the lowest line of not_modelled_lines: the band where the scatterings of the mediator's
    longitudinal mode are left out, where the plane has it, else the line of perturbative unitarity; None without a
    line."""
    cand = [lines[k] for k in ("longitudinal_left_out", "not_perturbative") if k in lines]
    if not cand:
        return None
    b = min(cand, key=lambda d: d["intercept"])
    return float(b["slope"]), float(b["intercept"])


def draw_not_allowed(ax, lx, G, boundary, color="0.45", hatch="\\\\\\\\"):
    """Hatch the region above the line log10 g = slope log10 M + intercept, over the plane's ranges."""
    if boundary is None:
        return
    slope, c = boundary
    lx = np.asarray(lx, dtype=np.float64)
    edge = slope * lx + c
    top = np.full_like(lx, max(G[-1], edge.max()) + 1.0)
    ax.fill_between(lx, np.clip(edge, G[0], None), top, facecolor="none", edgecolor=color, hatch=hatch, lw=0.0,
                    zorder=6)
    ax.plot(lx, edge, color=color, lw=0.8, zorder=6)


def hatch_above(ax, xs, ys, color="0.45"):
    """Hatch, as draw_not_allowed, the region above the polyline (xs, ys) (log10 axes)."""
    xs, ys = np.asarray(xs, dtype=float), np.asarray(ys, dtype=float)
    ax.fill_between(xs, ys, np.full_like(ys, ys.max() + 50.0), facecolor="none", edgecolor=color, hatch="\\\\\\\\",
                    lw=0.0, zorder=6)
    ax.plot(xs, ys, color=color, lw=0.8, zorder=6)
