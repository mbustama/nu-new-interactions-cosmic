"""The flux at each stage of propagation (the paper's appendix figure flux_stops): for L_e - L_mu at two masses,
the all-flavor flux relative to its arrival at the Milky Way, and the fraction of each flavor, at four stops of the
trip: arriving at the Milky Way, after it, near the Earth, and at the detector. The fluxes are in
data/flux_stops.json.
"""
import numpy as np
import matplotlib.pyplot as plt

#: The energy grid: 10 TeV to 30 PeV.
GRID = {"E_min_eV": 1e13, "E_max_eV": 3e16, "n_E_bins": 200, "n_z_bins": 100}
#: The stages' lines: the first dashed black, on top; the rest colorblind-safe colors, each thinner than the one
#: before and drawn over it, so that a stage that changes nothing shows as a thin line inside a thicker one.
COLORS = ["k", "#7570b3", "#1b9e77", "#e7298a"]
STYLES = ["--", "-", "-", "-"]
WIDTHS = [1.3, 3.0, 2.1, 1.3]
FLAVORS = [r"$\nu_e$", r"$\nu_\mu$", r"$\nu_\tau$"]
TRIP_CASES = [
    ("le_lmu_20", "L_e-L_mu", 1e-20, 1e-24, r"$L_e - L_\mu$, $M = 10^{-20}$ eV, $g' = 10^{-24}$"),
    ("le_lmu_26", "L_e-L_mu", 1e-26, 1e-27, r"$L_e - L_\mu$, $M = 10^{-26}$ eV, $g' = 10^{-27}$"),
]
STOPS = [("universe", "Arriving at the Milky Way"), ("galaxy", "After the Milky Way"),
         ("earth", "Near the Earth"), ("detector", "At the detector")]


def _stage_grid(columns, first_label, width_in=7.0, top=0.87):
    """The panels for `columns` cases: the all-flavor flux relative to the first stage, then the fraction of each
    flavor; one line per stage. Returns the figure and the axes [row][column]."""
    ncol = len(columns)
    fig = plt.figure(figsize=(width_in, 6.2))
    gs = fig.add_gridspec(4, ncol, height_ratios=[1.25, 1, 1, 1], hspace=0.12, wspace=0.28,
                          left=0.1, right=0.98, top=top, bottom=0.075)
    axes = [[fig.add_subplot(gs[r, c]) for c in range(ncol)] for r in range(4)]
    for c, (title, stages) in enumerate(columns):
        E0, F0 = stages[0][1]
        for k, (label, (E, F)) in enumerate(stages):
            kw = dict(color=COLORS[k], ls=STYLES[k], lw=WIDTHS[k], zorder=20 if k == 0 else 3 + k, label=label)
            axes[0][c].plot(E / 1e12, F.sum(axis=1) / F0.sum(axis=1), **kw)
            for i in range(3):
                axes[i + 1][c].plot(E / 1e12, F[:, i] / F.sum(axis=1), **kw)
        axes[0][c].set_title(title, fontsize=10.5, pad=6)
        for r in range(4):
            ax = axes[r][c]
            ax.set_xscale("log")
            ax.set_xlim(GRID["E_min_eV"] / 1e12, GRID["E_max_eV"] / 1e12)
            if r < 3:
                plt.setp(ax.get_xticklabels(), visible=False)
            ax.tick_params(labelsize=10)
        axes[3][c].set_xlabel(r"Neutrino energy, $E$ [TeV]", fontsize=11)
        for i in range(3):
            axes[i + 1][c].set_ylim(-0.05, 1.05)
            axes[i + 1][c].set_yticks([0, 0.5, 1])
        top = max(1.05, 1.08 * max(float(np.max(F.sum(axis=1) / F0.sum(axis=1))) for _, (_, F) in stages))
        axes[0][c].set_ylim(0, top)
    axes[0][0].set_ylabel("Flux relative\n" + first_label, fontsize=10.5)
    for i in range(3):
        axes[i + 1][0].set_ylabel("Fraction of " + FLAVORS[i], fontsize=10.5)
    handles, labels = axes[0][0].get_legend_handles_labels()
    return fig, axes, handles, labels


def figure():
    """The flux at the four stops of the trip, for two mediator masses."""
    from plotting import data as _data
    data = _data.arrays("flux_stops")
    columns = []
    for key, _, _, _, title in TRIP_CASES:
        E = data[f"{key}/E"]
        columns.append((title, [(label, (E, data[f"{key}/{s}"])) for s, label in STOPS]))
    fig, axes, handles, labels = _stage_grid(columns, "to its arrival", top=0.82)
    fig.legend(handles, labels, loc="upper center", ncol=2, fontsize=10, frameon=True, edgecolor="k",
               fancybox=False, bbox_to_anchor=(0.54, 0.985))
    return fig
