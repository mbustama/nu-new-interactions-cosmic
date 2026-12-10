"""The L_e - L_mu potential along the trip (Fig. 7 of the paper), against the oscillation term.

For the two L_e - L_mu cases of Fig. 7 (M = 1e-20 eV, g' = 1e-21 and 1e-24, the same paths), the potential over the
oscillation term, 2 E (1 + z) V / Delta m^2_21, at an observed energy of 500 TeV, along the stages of the trip: the
Universe (against redshift), one line of sight across the Milky Way, one path past the Sun (perpendicular to the
direction to it), and one chord through the Earth. Where it exceeds 1, the potential starts to set the flavor. The
dotted lines are the potential at the detector, which the earlier estimate applied along the whole trip. The
profiles are in data/potential_along_trip.json.
"""

from __future__ import annotations

import numpy as np


KEYS = ["le_20", "le_24"]


def load():
    """The profiles, by name (data/potential_along_trip.json)."""
    from plotting import data as store
    return store.arrays("potential_along_trip")


def figure(data=None):
    """One row, Fig. 7's columns: sigma / Delta m^2_21 along each stage for g' = 1e-21 and 1e-24 (solid), the value
    at the detector, which the earlier estimate applied along the whole trip (dotted), and 1 (gray dashed)."""
    import matplotlib.pyplot as plt
    from plotting import species_along_trip as tf

    d = data or load()
    # Fig. 7's layout (species_along_trip.figure): its widths, margins, row height and title spacing
    W, rh = 7.0, 1.35
    left, right, top, bottom = 0.62, 0.16, 0.55, 0.66
    H = top + bottom + rh
    scale = (W - left - right) / (tf.FIG3[-1][1] - tf.FIG3[0][0])
    cols = [(left + (a - tf.FIG3[0][0]) * scale, (b - a) * scale) for a, b in tf.FIG3]
    fig = plt.figure(figsize=(W, H))
    axs = [fig.add_axes([x / W, bottom / H, w / W, rh / H]) for x, w in cols]
    colors = {"le_20": "#9b2226", "le_24": "#005f73"}
    labels = {"le_20": r"$g' = 10^{-21}$", "le_24": r"$g' = 10^{-24}$"}
    for key in KEYS:
        col = colors[key]
        e = d[f"{key}/galaxy_edges_kpc"]
        g = d[f"{key}/galaxy"]
        stages = [(d[f"{key}/z"], d[f"{key}/universe"]),
                  # the last segment out to the panel's edge, as Fig. 7 (no Galactic structure that close)
                  (np.concatenate([[2e-3], np.repeat(e, 2)[1:-1]]), np.concatenate([[g[0]], np.repeat(g, 2)])),
                  (d[f"{key}/sun_x_au"], d[f"{key}/sun"]),
                  (d[f"{key}/earth_l_km"], d[f"{key}/earth"])]
        for ax, (x, y) in zip(axs, stages):
            ax.plot(x, y, color=col, lw=1.6, label=labels[key])
            ax.axhline(float(d[f"{key}/detector"]), color=col, lw=1.0, ls=":")
    for ax in axs:
        ax.axhline(1.0, color="0.5", lw=0.8, ls="--")
        ax.set_yscale("log")
        ax.set_ylim(1e-12, 1e17)
        ax.set_yticks([1e-12, 1e-8, 1e-4, 1e0, 1e4, 1e8, 1e12, 1e16])
        # "1" for 10^0
        ax.yaxis.set_major_formatter(plt.FuncFormatter(
            lambda v, _: "1" if abs(v - 1.0) < 1e-9 else r"$10^{%d}$" % int(round(np.log10(v)))))
        ax.tick_params(labelsize=8, which="major", length=3.0, width=0.6, pad=2)
        ax.tick_params(axis="x", which="major", pad=4)
        ax.tick_params(which="minor", length=1.5, width=0.5)
    for ax in axs[1:]:
        ax.set_yticklabels([])
    axs[0].set_xlim(tf.SHELL[1], 0.0)
    axs[1].set_xscale("log")
    axs[1].set_xlim(30.0, 2e-3)
    axs[1].set_xticks([10.0, 1.0, 0.1, 0.01])
    axs[2].set_xscale("log")
    axs[2].set_xlim(1e4, 5e-5)
    axs[2].set_xticks([1e3, 1e0, 1e-3])
    axs[3].set_xlim(0.0, float(d["le_20/earth_l_km"][-1]))
    axs[3].set_xticks([0, 2000, 4000, 6000, 8000])
    axs[3].xaxis.set_minor_locator(plt.MultipleLocator(1000))
    for c, ax in enumerate(axs):
        fig.text((cols[c][0] + 0.5 * cols[c][1]) / W, (bottom + rh + 0.3) / H, tf.TITLES[c], fontsize=10,
                 ha="center", va="bottom")
    axs[0].set_xlabel(r"Redshift, $z$", fontsize=10)
    axs[1].set_xlabel("Distance to\nthe Sun [kpc]", fontsize=10)
    axs[2].set_xlabel("Distance to\nthe Earth [AU]", fontsize=10)
    axs[3].set_xlabel("Distance inside\nthe Earth [km]", fontsize=10)
    fig.text(0.018, (bottom + 0.5 * rh) / H, "Potential / oscillation term", rotation=90,
             ha="left", va="center", fontsize=10)
    # the case above the first panel, as Fig. 7's rows
    fig.text(cols[0][0] / W, (bottom + rh + 0.05) / H,
             r"Lepton-number $L_e - L_\mu$: $M = 10^{-20}$ eV (range 132 AU), at $E = 500$ TeV", fontsize=8.5,
             va="bottom", ha="left")
    # in place, no legend
    a0 = axs[0]
    a1 = axs[1]                            # the couplings by their curves, near the Sun's end of the Galaxy
    a1.text(0.06, 3e5, labels["le_20"], color=colors["le_20"], fontsize=8, ha="center", va="bottom")
    a1.text(0.06, 3e-5, labels["le_24"], color=colors["le_24"], fontsize=8, ha="center", va="top")
    a0.text(0.03, 1e12, "Potential at detector (earlier estimate)", transform=a0.get_yaxis_transform(),
            color="0.35", fontsize=7, ha="left", va="center")
    return fig
