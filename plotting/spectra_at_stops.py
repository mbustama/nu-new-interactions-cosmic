"""The energy spectrum of each flavor at the end of each stage of the trip (Fig. 8 of the paper), for the cases
of Fig. 7: one row per case, one column per stage (arriving at the Milky Way, after it, near the Earth, at the
detector). Each panel: the flux of each species, neutrinos (solid) and antineutrinos (dashed) of each flavor, over
the all-flavor flux without a new interaction, from extragalactic sources only; dotted, each flavor's share without
a new interaction. The spectra are in data/spectra_at_stops.json.
"""

from __future__ import annotations

#: The stops at the end of each stage of Fig. 7, titled as its columns.
STOPS = [("universe", "The Universe"), ("galaxy", "The Milky Way"), ("earth", "Near the Sun"),
         ("detector", "Inside the Earth")]
#: Rows as in Fig. 7 (species_along_trip.ROWS): where along the trip each example acts, first to last; then L_e - L_mu
#: at the same mass with a weaker coupling, where the Sun's potential sets the flavor.
ROW_KEYS = ["si", "dp", "le", "le24"]
#: Each row's key in species_along_trip.ROWS, whose labels this figure shares with Fig. 7.
TJ_KEY = {"si": "si", "dp": "dp", "le": "le_20", "le24": "le_24"}
#: The gap (points) between the x label and the tick labels, as measured in Fig. 7.
X_GAP_PT = 4.0


def load():
    """The spectra, by name (data/spectra_at_stops.json)."""
    from plotting import data as store
    return store.arrays("spectra_at_stops")


def figure(data=None):
    """One row per case, one column per stage of Fig. 7, the flux at its end: each species' flux over the all-flavor
    flux without a new interaction (neutrinos solid, antineutrinos dashed, as in Fig. 7), and each flavor's share per
    kind without it (dotted; without a new interaction neutrinos and antineutrinos carry the same flavor shares, to
    the Standard Model potential in the Earth, below 3.3e-3 of a mass state's flavor share above 1 TeV, Sec. III).
    Layout, titles and label positions as Fig. 7's (species_along_trip)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MultipleLocator
    from plotting import species_along_trip as tj

    d = data or load()
    EG = d["E"] / 1e9
    labels = dict(tj.ROWS)
    W, rh = 7.0, 1.2                       # width and row height (inches); the height follows from the rows
    left, right, top, bottom, rgap, cgap = 0.62, 0.12, 0.55, 0.50, 0.34, 0.08
    H = top + bottom + rgap * (len(ROW_KEYS) - 1) + rh * len(ROW_KEYS)
    cw = (W - left - right - cgap * (len(STOPS) - 1)) / len(STOPS)
    fig = plt.figure(figsize=(W, H))
    grid = []
    for r, key in enumerate(ROW_KEYS):
        y0 = H - top - (r + 1) * rh - r * rgap
        tot = d[f"{key}/none"].sum(axis=1)
        row = []
        for c, (s, title) in enumerate(STOPS):
            x0 = left + c * (cw + cgap)
            ax = fig.add_axes([x0 / W, y0 / H, cw / W, rh / H])
            for f in range(3):
                ax.plot(EG, 0.5 * d[f"{key}/none"][:, f] / tot, color=tj.FLAVOR_COLORS[f], lw=0.9, ls=":")
                for k, ls, lw in ((0, "-", 1.5), (1, tj.ANTI_DASH, 1.2)):
                    ax.plot(EG, d[f"{key}/{s}"][k, :, f] / tot, color=tj.FLAVOR_COLORS[f], ls=ls, lw=lw)
            ax.set_xscale("log")
            ax.set_xlim(EG[0], EG[-1])
            ax.set_ylim(0.0, 0.3)  # up to 0.3
            ax.set_xticks([1e4, 1e5, 1e6, 1e7])
            ax.yaxis.set_major_locator(MultipleLocator(0.1))
            ax.yaxis.set_minor_locator(MultipleLocator(0.025))
            ax.tick_params(labelsize=8, which="major", length=3.0, width=0.6, pad=2)
            ax.tick_params(axis="x", which="major", pad=4)
            ax.tick_params(which="minor", length=1.5, width=0.5)
            if c > 0:
                ax.set_yticklabels([])
            if r < len(ROW_KEYS) - 1:
                ax.tick_params(labelbottom=False)
            if r == 0:                     # Fig. 7's titles, at its distance from the panels
                fig.text((x0 + 0.5 * cw) / W, (y0 + rh + 0.3) / H, title, fontsize=10, ha="center", va="bottom")
            row.append(ax)
        grid.append(row)
        fig.text(left / W, (y0 + rh + 0.05) / H, labels[TJ_KEY[key]], fontsize=8.5, va="bottom", ha="left")
    # the dotted lines named in the first panel; one legend, three columns, center right in the second panel
    grid[0][0].text(EG[-1] / 1.4, 0.178, "No new interaction", fontsize=7.5, color="0.25", ha="right",
                    va="bottom")
    handles = [Line2D([], [], color=tj.FLAVOR_COLORS[f], lw=1.5, label=tj.FLAVORS[f]) for f in range(3)]
    handles += [Line2D([], [], color="k", lw=1.5, ls="-", label=r"$\nu$"),
                Line2D([], [], color="k", lw=1.2, ls=tj.ANTI_DASH, label=r"$\bar\nu$")]
    # two legends in the second panel, as in Fig. 7: the flavors (three columns), and below them neutrinos and
    # antineutrinos (two columns), the second placed under the first as measured after drawing
    kw = dict(fontsize=8, frameon=True, edgecolor="k", fancybox=False, handlelength=1.6, columnspacing=0.8,
              handletextpad=0.4)
    leg1 = grid[0][1].legend(handles=handles[:3], loc="upper right", ncol=3, borderaxespad=0.3, **kw)
    leg1.get_frame().set_linewidth(0.6)
    grid[0][1].add_artist(leg1)
    fig.canvas.draw()
    bb = leg1.get_window_extent(fig.canvas.get_renderer()).transformed(grid[0][1].transAxes.inverted())
    leg2 = grid[0][1].legend(handles=handles[3:], loc="upper right", ncol=2, borderaxespad=0.0,
                             bbox_to_anchor=(bb.x1, bb.y0 - 0.025), **kw)
    leg2.get_frame().set_linewidth(0.6)
    # the x label at Fig. 7's distance from the tick labels; the y label at Fig. 7's place
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    y_tl = min(tl.get_window_extent(rend).y0 for ax in grid[-1] for tl in ax.get_xticklabels() if tl.get_text())
    fig.text((left + 0.5 * (W - left - right)) / W, (y_tl - X_GAP_PT * fig.dpi / 72.0) / (H * fig.dpi),
             r"Neutrino energy, $E$ [GeV]", fontsize=10, ha="center", va="top")
    fig.text(0.018, (bottom + 0.5 * (H - top - bottom)) / H,
             "Flux of each species / total without a new interaction", rotation=90, ha="left", va="center",
             fontsize=10)
    return fig
