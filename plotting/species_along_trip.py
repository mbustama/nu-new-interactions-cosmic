"""The six species along the trip (Fig. 7 of the paper): the flux of each flavor of neutrinos and antineutrinos
against position, from the sources to the detector, at an observed energy of 500 TeV, from sources in one redshift
shell (z = 1.8-2.2); one row per case, one column per stage of the trip, lined up with Fig. 1's panels: the Universe,
the Milky Way, near the Sun, inside the Earth.

Rows, in the order in which their effects act along the trip:
  si     -- secret interactions, a Majorana scalar coupled to nu_tau, M = 10 MeV, g = 0.18: absorption in the Universe;
  dp     -- the dark portal coupled to nu_tau, M = 1e-3 eV, g_D |U_tau4|^2 = 5.62e-7: decays and scatterings on the
            relics in the Universe;
  le_20  -- L_e - L_mu, M = 1e-20 eV, g' = 1e-21: the Milky Way's potential sets the flavor;
  le_24  -- L_e - L_mu, M = 1e-20 eV, g' = 1e-24: the Sun's potential sets the flavor.
The fluxes are in data/species_along_trip.json.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch, Rectangle


#: The sources' redshift shell and the observed energy (eV) of every row.
SHELL = (1.8, 2.2)
E_OBS = 5e14
ROWS = [("si", r"Secret interactions: scalar on $\nu_\tau$, $M = 10$ MeV, $g = 0.18$"),
        ("dp", r"Dark portal: coupled to $\nu_\tau$, $M = 10^{-3}$ eV, $g_D |U_{\tau 4}|^2 = 5.6 \times 10^{-7}$"),
        ("le_20", r"Lepton-number $L_e - L_\mu$: $M = 10^{-20}$ eV (range 132 AU), $g' = 10^{-21}$"),
        # the same mass with a weaker coupling, where the Sun's potential sets the flavor
        ("le_24", r"Lepton-number $L_e - L_\mu$: $M = 10^{-20}$ eV (range 132 AU), $g' = 10^{-24}$")]
#: The zoom-in insets of the last column: row key -> (y range, inset place in axes fraction).
INSETS = {"si": ((0.0032, 0.0037), (0.30, 0.38, 0.62, 0.40)),
          "le_24": ((0.2120, 0.2176), (0.30, 0.22, 0.62, 0.40))}
FLAVOR_COLORS = ["#d95f02", "#7570b3", "#1b9e77"]
FLAVORS = [r"$\nu_e$", r"$\nu_\mu$", r"$\nu_\tau$"]
ANTI_DASH = (0, (3.2, 1.6))
#: Fig. 1's panels (trip_illustration.PANELS, inches across 7.0) and titles.
FIG3 = [(0.04, 2.62), (2.80, 4.30), (4.48, 5.40), (5.58, 6.96)]
TITLES = ["The Universe", "The Milky Way", "Near the Sun", "Inside the Earth"]


def load():
    """The fluxes along the trip, by name (data/species_along_trip.json)."""
    from plotting import data as store
    return store.arrays("species_along_trip")


def figure(data=None):
    """The figure: one row per benchmark, one column per stage of the trip (Fig. 3's), the flux of each species over
    the total once the shell's sources stop emitting."""
    d = data or load()
    W = 7.0
    left, right = 0.62, 0.16
    scale = (W - left - right) / (FIG3[-1][1] - FIG3[0][0])
    cols = [(left + (a - FIG3[0][0]) * scale, (b - a) * scale) for a, b in FIG3]
    top, bottom, rgap = 0.55, 0.66, 0.32  # rows further apart; legend in the first panel
    rh = 1.35 if len(ROWS) > 3 else 1.68      # row height (inches); the figure's height follows from the rows
    H = top + bottom + rgap * (len(ROWS) - 1) + rh * len(ROWS)
    L_chord = float(d["le_20/earth_x"][-1])
    fig = plt.figure(figsize=(W, H))
    for r, (key, label) in enumerate(ROWS):
        y0 = H - top - (r + 1) * rh - r * rgap
        axs = [fig.add_axes([x / W, y0 / H, w / W, rh / H]) for x, w in cols]
        z, U = d[f"{key}/z"], d[f"{key}/universe"]
        norm = U[:, int(np.argmax(z <= SHELL[0]))].sum()
        stages = [(z, U)]
        if f"{key}/galaxy" in d:
            S = d[f"{key}/sun"]
            stages += [(np.maximum(d[f"{key}/galaxy_x"], 2e-3), d[f"{key}/galaxy"]),
                       # no potential acts beyond the Sun path's start: the Galaxy's end out to the panel's edge
                       (np.concatenate([[1e4], np.maximum(d[f"{key}/sun_x"], 5e-5)]),
                        np.concatenate([S[:, :1], S], axis=1)),
                       (d[f"{key}/earth_x"], d[f"{key}/earth"])]
        else:                       # secret interactions: no potential, no local process; the arrival, unchanged
            last = np.repeat(U[:, -1:], 2, axis=1)
            stages += [(np.array([30.0, 2e-3]), last), (np.array([1e4, 5e-5]), last), (np.array([0.0, L_chord]), last)]
        ymax = 0.0
        for ax, (x, F) in zip(axs, stages):
            for s, ls in ((0, "-"), (1, ANTI_DASH)):
                for f in range(3):
                    y = F[s, :, f] / norm
                    ax.plot(x, y, color=FLAVOR_COLORS[f], ls=ls, lw=1.5 if s == 0 else 1.2)
                    ymax = max(ymax, float(np.max(y)))
        if key in INSETS:                  # zoom into the last panel, where the species lie close together
            (ylo, yhi), place = INSETS[key]
            x, F = stages[-1]
            ins = axs[-1].inset_axes(place)
            for s, ls in ((0, "-"), (1, ANTI_DASH)):
                for f in range(3):
                    ins.plot(x, F[s, :, f] / norm, color=FLAVOR_COLORS[f], ls=ls, lw=1.2 if s == 0 else 1.0)
            ins.set_xlim(0.0, L_chord)
            ins.set_ylim(ylo, yhi)
            ins.set_xticks([])
            ins.set_yticks([ylo + 0.2 * (yhi - ylo), yhi - 0.2 * (yhi - ylo)])
            ins.yaxis.set_major_formatter(plt.FormatStrFormatter("%.4f" if yhi < 0.01 else "%.3f"))
            ins.tick_params(labelsize=6, length=2.0, width=0.5, pad=1)
            ins.minorticks_off()
            # the zoomed region and four leaders, one from each of its corners to the inset's
            ax = axs[-1]
            ax.add_patch(Rectangle((0.0, ylo), L_chord, yhi - ylo, fill=False, ec="0.4", lw=0.6, zorder=5))
            for (xa, ya), (xb, yb) in zip([(0.0, ylo), (L_chord, ylo), (0.0, yhi), (L_chord, yhi)],
                                          [(0, 0), (1, 0), (0, 1), (1, 1)]):
                ax.add_artist(ConnectionPatch(xyA=(xa, ya), coordsA=ax.transData, xyB=(xb, yb),
                                              coordsB=ins.transAxes, color="0.4", lw=0.6, zorder=5))
        for c, ax in enumerate(axs):
            ax.set_ylim(0.0, 1.12 * ymax)
            ax.tick_params(labelsize=8, which="major", length=3.0, width=0.6, pad=2)
            ax.tick_params(axis="x", which="major", pad=4)          # the x labels further from the axis
            ax.tick_params(which="minor", length=1.5, width=0.5)
            if c > 0:
                ax.set_yticklabels([])
            if r < len(ROWS) - 1:
                ax.set_xticklabels([])
            if r == 0:
                fig.text((cols[c][0] + 0.5 * cols[c][1]) / W, (y0 + rh + 0.3) / H, TITLES[c], fontsize=10,
                         ha="center", va="bottom")
        if r == 0:
            ax_legend = axs[0]
        axs[0].set_xlim(SHELL[1], 0.0)
        axs[0].axvspan(SHELL[0], SHELL[1], color="0.9", lw=0, zorder=0)
        axs[1].set_xscale("log")
        axs[1].set_xlim(30.0, 2e-3)
        axs[1].set_xticks([10.0, 1.0, 0.1, 0.01])
        axs[2].set_xscale("log")
        axs[2].set_xlim(1e4, 5e-5)
        axs[2].set_xticks([1e3, 1e0, 1e-3])
        axs[3].set_xlim(0.0, L_chord)
        axs[3].set_xticks([0, 2000, 4000, 6000, 8000])
        axs[3].xaxis.set_minor_locator(plt.MultipleLocator(1000))
        if r < len(ROWS) - 1:              # tick labels on the bottom row only (set_xticks above re-enables them)
            for ax in axs:
                ax.tick_params(labelbottom=False)
        fig.text(cols[0][0] / W, (y0 + rh + 0.05) / H, label, fontsize=8.5, va="bottom", ha="left")
        if r == 0:
            axs[0].text(np.mean(SHELL), 0.5 * ymax, "Sources", rotation=90, ha="center", va="center", fontsize=7.5,
                        color="0.4")
        if r == len(ROWS) - 1:
            axs[0].set_xlabel(r"Redshift, $z$", fontsize=10)
            axs[1].set_xlabel("Distance to\nthe Sun [kpc]", fontsize=10)
            axs[2].set_xlabel("Distance to\nthe Earth [AU]", fontsize=10)
            axs[3].set_xlabel("Distance inside\nthe Earth [km]", fontsize=10)
    # one y label for all rows, on one line
    y_lo = bottom / H
    y_hi = (H - top) / H
    # the axis labels at the column titles' size, the y label nearer the axis
    fig.text(0.018, 0.5 * (y_lo + y_hi), "Flux of each species / total at emission", rotation=90, ha="left",
             va="center", fontsize=10)
    handles = [Line2D([], [], color=FLAVOR_COLORS[f], lw=1.5, label=FLAVORS[f]) for f in range(3)]
    handles += [Line2D([], [], color="k", lw=1.5, ls="-", label=r"$\nu$"),
                Line2D([], [], color="k", lw=1.2, ls=ANTI_DASH, label=r"$\bar\nu$")]
    # two legends in the first panel: the flavors, then neutrinos and antineutrinos below them
    kw = dict(fontsize=8, frameon=True, edgecolor="k", fancybox=False, handlelength=2.0, borderaxespad=0.4)
    leg1 = ax_legend.legend(handles=handles[:3], loc="upper right", **kw)
    leg1.get_frame().set_linewidth(0.6)
    ax_legend.add_artist(leg1)
    # the second box right under the first, measured after drawing (a fixed anchor overlapped when the labels changed)
    fig.canvas.draw()
    bb = leg1.get_window_extent(fig.canvas.get_renderer()).transformed(ax_legend.transAxes.inverted())
    kw2 = dict(kw, borderaxespad=0.0)
    leg2 = ax_legend.legend(handles=handles[3:], loc="upper right", bbox_to_anchor=(bb.x1, bb.y0 - 0.03), **kw2)
    leg2.get_frame().set_linewidth(0.6)
    return fig
