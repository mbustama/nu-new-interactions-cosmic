"""What each ingredient of the calculation does, one column per family of mediators (Fig. 9 of the paper).

In each column the ingredients are added one at a time. Top: the flavor composition at Earth (weighted by IceCube's
MESE events over 5 TeV - 10 PeV, as in the fits) against IceCube's MESE flavor likelihood at 68% and 95% C.L.
Bottom: the all-flavor flux at the detector relative to no new interaction.

Columns (each example is disfavored at 95% C.L.; extragalactic flux only):
  le -- L_e - L_mu, M = 1e-20 eV, g' = 1e-21: the earlier estimate (the potential at the detector only), + the
        potentials along the whole trip, + decays.
  dp -- the dark portal coupled to nu_tau, M = 1e-3 eV, g_D |U_tau4|^2 = 5.62e-7: decays, + scatterings on the relics.
  si -- secret interactions, a Majorana scalar coupled to nu_tau, M = 10 MeV, g = 0.18: absorption on the relics
        (secondaries dropped), + the secondaries; dotted, the full calculation with every relic at rest.
The reference ('none') turns the new interaction off. The fluxes, compositions and IceCube's likelihood are in
data/three_classes.json.
"""

from __future__ import annotations

import numpy as np


#: The energies over which the flavor composition is averaged, as in the fits to IceCube's MESE flavor likelihood.
FLAVOR_BAND_EV = (5e12, 1e16)
#: Colors: the earlier estimate gray, the intermediate step teal, the full calculation red; IceCube blue.
GRAY, TEAL, RED, IC = "0.35", "#0a9396", "#9b2226", "#4477aa"
#: What the figure draws per column: title, parameters, steps (cache key, color), and the step labels inside the
#: triangle: (point index: 0 = no new interaction, n = step n; text; position in triangle coordinates).
PANELS = {
    "le": (r"$L_e - L_\mu$", r"$M = 10^{-20}$ eV, $g' = 10^{-21}$",
           [("detector_only", GRAY), ("potentials", TEAL), ("decays", RED)],
           [(1, "Earlier\nestimate", (0.50, 0.675)), (2, "+ Potentials\nalong the trip", (0.25, 0.05)),
            (3, "+ Decays", (0.75, 0.025))]),
    "dp": (r"Dark portal, coupled to $\nu_\tau$", r"$M = 10^{-3}$ eV, $g_D |U_{\tau 4}|^2 = 5.6 \times 10^{-7}$",
           [("decays", TEAL), ("full", RED)],
           [(0, "No new\ninteraction", (0.24, 0.05)), (1, "Decays", (0.55, 0.03)),
            (2, "+ Relic\nscatterings", (0.875, 0.04))]),
    "si": (r"Secret interactions, scalar on $\nu_\tau$", r"$M = 10$ MeV, $g = 0.18$",
           [("absorption", TEAL), ("full", RED)],
           [(1, "Absorption\non relics", (0.48, 0.585)), (2, "+ Secondaries", (0.64, 0.03))]),
}


def _xy(f):
    """Ternary (f_e, f_mu) -> Cartesian, f_e along the bottom edge, f_mu up the right edge."""
    return np.array([f[0] + 0.5 * f[1], 0.5 * np.sqrt(3.0) * f[1]])


def load():
    """The fluxes, the flavor compositions and IceCube's MESE flavor likelihood, by name (data/three_classes.json)."""
    from plotting import data as store
    return store.arrays("three_classes")


def figure():
    import matplotlib.pyplot as plt
    import ternary
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
    from plotting.style import unity_label

    FX = load()
    E = FX["E"]
    fs, lfs = 7.5, 5.5          # axis-label and step-label font sizes
    # IceCube's MESE flavor likelihood on a grid (Delta chi^2 from its minimum)
    g = FX["mese_grid"]
    FE, FM = np.meshgrid(g, g)
    C = FX["mese_delta_chi2"]
    X, Y = _xy((FE, FM))

    fig = plt.figure(figsize=(7.0, 3.9))
    for c, key in enumerate(("le", "dp", "si")):
        name, par, steps, labels = PANELS[key]
        comp = lambda k: FX[f"composition/{key}_{k}"]
        x0 = c / 3.0
        fig.patches.append(FancyBboxPatch((x0 + 0.012, 0.012), 0.31, 0.976, boxstyle="round,pad=0,rounding_size=0.015",
                                          transform=fig.transFigure, fill=False, lw=0.7, ec="black", zorder=0))
        fig.text(x0 + 0.167, 0.972, name, ha="center", va="top", fontsize=8.5)
        fig.text(x0 + 0.167, 0.922, par, ha="center", va="top", fontsize=7.5)

        # top: the flavor triangle
        ax = fig.add_axes([x0 + 0.031, 0.355, 0.272, 0.53])
        tax = ternary.TernaryAxesSubplot(ax=ax, scale=1)
        ax.axis("off")
        tax.set_background_color(color="white", alpha=1.0)     # the library's default is a light gray
        tax.boundary(linewidth=0.7)
        tax.gridlines(color="gray", multiple=0.2, linewidth=0.35, ls="-", alpha=0.5)
        tax.left_axis_label(r"$f_{\tau, \oplus}$", fontsize=fs, offset=0.16)
        tax.right_axis_label(r"$f_{\mu, \oplus}$", fontsize=fs, offset=0.16)
        tax.bottom_axis_label(r"$f_{e, \oplus}$", fontsize=fs, offset=0.075)
        tax.ticks(axis="blr", linewidth=0.35, multiple=0.2, offset=0.025, clockwise=False, tick_formats="%.1f",
                  fontsize=6)
        ax.contourf(X, Y, C, levels=[0, 2.30], colors=[IC], alpha=0.85, zorder=2)
        ax.contourf(X, Y, C, levels=[2.30, 5.99], colors=[IC], alpha=0.35, zorder=2)
        # the points: no new interaction, then each step; points closer than about one marker are drawn side by side
        # around their mean (display only)
        keys = ["none"] + [k for k, _ in steps]
        cols = ["k"] + [col for _, col in steps]
        P = [_xy(comp(k)) for k in keys]
        shown = [p.copy() for p in P]
        i = 0
        while i < len(P):
            j = i
            while j + 1 < len(P) and np.hypot(*(P[j + 1] - P[i])) < 0.04:
                j += 1
            if j > i:
                mean = np.mean(P[i:j + 1], axis=0)
                for q in range(i, j + 1):
                    shown[q] = mean + np.array([(q - (i + j) / 2.0) * 0.055, 0.0])
            i = j + 1
        for q in range(1, len(P)):
            if np.hypot(*(P[q] - P[q - 1])) > 0.04:
                rad = 0.3 if (key == "le" and q < 3) else 0.0
                ax.add_patch(FancyArrowPatch(tuple(shown[q - 1]), tuple(shown[q]), arrowstyle="-|>", mutation_scale=7,
                                             lw=1.0, color=cols[q], zorder=6, shrinkA=3, shrinkB=5,
                                             connectionstyle=f"arc3,rad={rad}"))
        for q, p in enumerate(shown):
            if q == 0:
                ax.scatter(*p, s=12, color="k", zorder=8)
            else:
                ax.scatter(*p, s=58, color=cols[q], edgecolor="w", lw=0.9, zorder=7)
                ax.scatter(*p, s=14, marker=r"$%d$" % q, color="w", lw=0, zorder=8)
        ax.set_aspect("equal")
        tax.clear_matplotlib_ticks()
        tax._redraw_labels()
        for q, text, pos in labels:
            ax.annotate(text, xy=tuple(shown[q]), xytext=pos, fontsize=lfs, ha="center", va="center", linespacing=1.0,
                        zorder=9, arrowprops=dict(arrowstyle="-", lw=0.4, color="0.25", shrinkA=1.5,
                                                  shrinkB=3.5 if q else 2.5))
        if key == "dp":   # the MESE regions, labeled once, in the central triangle
            for xy_r, xy_t, t, rel in (((0.50, 0.40), (0.50, 0.553), r"MESE 68\% C.L.", (0.5, 0.0)),
                                       ((0.71, 0.43), (0.50, 0.600), r"MESE 95\% C.L.", (1.0, 0.1))):
                ax.annotate(t, xy=xy_r, xytext=xy_t, fontsize=4.8, ha="center", va="center", zorder=9,
                            arrowprops=dict(arrowstyle="-", lw=0.4, color="0.25", shrinkA=0.5, shrinkB=0, relpos=rel))

        # bottom: the all-flavor flux relative to no new interaction
        bx = fig.add_axes([x0 + (0.085 if c == 0 else 0.167 - 0.1075), 0.1, 0.215, 0.22])
        ref = FX[f"{key}_none"].sum(axis=1)
        bx.axhline(1.0, color="k", lw=0.6, ls=":", zorder=1)
        EG = E / 1e9  # GeV, as every energy axis of the paper
        for k, color in steps:
            bx.plot(EG, FX[f"{key}_{k}"].sum(axis=1) / ref, color=color, lw=1.2,
                    ls="-" if color == RED else (0, (3, 1.6)))
        if key == "si" and "si_rest" in FX:  # the full calculation with every relic at rest
            bx.plot(EG, FX["si_rest"].sum(axis=1) / ref, color=GRAY, lw=1.0, ls=(0, (1, 1.2)), zorder=6)
            bx.text(1.4e4, 1.6e-3, "Dotted: relics at rest", fontsize=5.5, color=GRAY, ha="left", va="bottom")
        bx.set_xscale("log")
        bx.set_xlim(1e4, 3e7)
        bx.set_yscale("log")
        bx.set_ylim(1e-3, 3)
        unity_label(bx.yaxis)  # "1" for 10^0
        bx.set_xlabel(r"Neutrino energy, $E$ [GeV]", fontsize=fs, labelpad=1)
        if c == 0:
            bx.set_ylabel("Flux relative to\nno new interaction", fontsize=fs, labelpad=2)
        bx.tick_params(labelsize=6.5, which="major", length=2.5, width=0.5)
        bx.tick_params(axis="x", which="both", pad=2.4)
        bx.tick_params(axis="y", which="both", pad=3.2)
        bx.tick_params(which="minor", length=1.3, width=0.4)
        for s in bx.spines.values():
            s.set_linewidth(0.6)
    return fig
