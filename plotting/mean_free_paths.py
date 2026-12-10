"""The mean free paths and decay lengths at z = 0, one panel per family of mediators (Fig. 5 of the paper), for
the examples of Fig. 4.

* L_e - L_mu (M = 1e-20 eV, g' = 1e-21) and the dark portal coupled to nu_tau (M = 1e-3 eV, g_D |U_tau4|^2 =
  5.6e-7): the decay lengths of nu_2 and nu_3, c / Gamma_i, with Gamma_i the lab-frame rate of nu_i -> nu_j + mediator
  summed over j, and the mean free path of nu_3 for the scatterings on the relics that move it to another state; for
  L_e - L_mu, these include the collisions of the mediator's longitudinal mode.
* Secret interactions (a scalar with Majorana neutrinos, M = 10 MeV, g = 0.18, coupled to nu_tau): the mean free path
  of nu_3 on all three relics, channel by channel, as in the appendix figure (mean_free_paths_by_relic.py).

The neutrinos: m_1 = 1e-6 eV, normal ordering, NuFIT 6.1. The numbers are in data/mean_free_paths.json.
"""

from __future__ import annotations

import numpy as np
from plotting import mean_free_paths_by_relic as si_mfp


#: The two light-vector examples: key, model, mass (eV), coupling, flavor texture.
EXAMPLES = [("le", "L_e-L_mu", 1e-20, 1e-21), ("dp", "dark_portal_tau", 1e-3, 5.62e-7)]
COLORS = {"nu2": "#0a9396", "nu3": "#9b2226", "scat": "#6a4c93"}


def common_xlabel(fig, axes, text, size=22):
    """One x label for a row of panels, centred under them, just below their tick labels (measured on the drawn
    figure)."""
    fig.canvas.draw()
    ren, inv = fig.canvas.get_renderer(), fig.transFigure.inverted()
    y = min(inv.transform(ax.get_tightbbox(ren).p0)[1] for ax in axes)
    x = 0.5 * (axes[0].get_position().x0 + axes[-1].get_position().x1)
    return fig.text(x, y - 0.01, text, ha="center", va="top", fontsize=size)


def _along(ax, x0, y0, x1, y1):
    """The angle (degrees) on screen of the segment (x0, y0)-(x1, y1) in data coordinates."""
    p0, p1 = ax.transData.transform([(x0, y0), (x1, y1)])
    return float(np.degrees(np.arctan2(p1[1] - p0[1], p1[0] - p0[0])))


def load():
    """The decay lengths and mean free paths, by name (data/mean_free_paths.json); secret interactions under si/."""
    from plotting import data as store
    return store.arrays("mean_free_paths")


def figure():
    """One row, three panels: L_e - L_mu, the dark portal, secret interactions; c/Gamma in Mpc versus E in GeV, the
    y axis of the 4 x 4 (0.1 to 1e15 Mpc), the Hubble length dashed; one legend across the top; the decays labelled
    along their lines too; in the third panel, the 4 x 4's schematic arrows."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, LogLocator, NullFormatter
    from matplotlib.transforms import blended_transform_factory
    from plotting.style import PANEL

    d = load()
    E, rows, cols, _ = si_mfp.load("mean_free_paths", prefix="si/")
    EG = E / 1e9
    y_lo, y_hi = 1e-8, 1e15
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(3 * 1.05 * PANEL[0], 1.2 * PANEL[1]))
    fig.subplots_adjust(left=0.075, right=0.99, top=0.70, bottom=0.13, wspace=0.05)
    for ax in axes:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(si_mfp.E_FIG_MIN / 1e9, si_mfp.E_FIG_MAX / 1e9)
        ax.set_ylim(y_lo, y_hi)
    titles = ["$L_e - L_\\mu$\n" r"$M = 10^{-20}$ eV, $g' = 10^{-21}$",
              "Dark portal, coupled to $\\nu_\\tau$\n"
              r"$M = 10^{-3}$ eV, $g_D |U_{\tau 4}|^2 = 5.6 \times 10^{-7}$",
              "Secret interactions, scalar $\\phi$, Majorana $\\nu$\n"
              r"$M$ = 10 MeV, $g = 0.18$ (coupled to $\nu_\tau$), all relics"]
    for ax, (key, *_r) in zip(axes[:2], EXAMPLES):
        dec, sc = d[f"{key}_decay_mpc"], d[f"{key}_scatter_mpc"]
        for i, name, frac, f, va in ((1, r"Decay of $\nu_2$", 0.22, 4.0, "bottom"),
                                     (2, r"Decay of $\nu_3$", 0.55, 0.25, "top")):
            color = COLORS["nu2" if i == 1 else "nu3"]
            ax.plot(EG, dec[:, i], color=color, lw=2.0)
            j = int(frac * (len(EG) - 1))
            ax.text(EG[j], dec[j, i] * f, name, color=color, fontsize=16, ha="left", va=va,
                    rotation=_along(ax, EG[j], dec[j, i], EG[j + 50], dec[j + 50, i]), rotation_mode="anchor")
        gE, gl = d.get(f"{key}_goldstone_E_eV"), d.get(f"{key}_goldstone_mpc")
        if gl is not None and np.isfinite(gl).any():      # the longitudinal mode's collisions (L_e - L_mu)
            ax.plot(gE / 1e9, 1.0 / (1.0 / gl + 1.0 / sc[2]), color=COLORS["scat"], lw=2.0)
        elif sc[2] < y_hi:
            ax.axhline(sc[2], color=COLORS["scat"], lw=2.0)
        else:
            ax.annotate("", xy=(0.06, 0.84), xytext=(0.06, 0.70), xycoords="axes fraction",
                        arrowprops=dict(arrowstyle="-|>", color=COLORS["scat"], lw=1.6, mutation_scale=16))
            ax.text(0.09, 0.77, "Scatterings of $\\nu_3$ on the relics:\nat $\\sim 10^{%d}$ Mpc, off the scale"
                    % int(round(np.log10(sc[2]))), transform=ax.transAxes, fontsize=15, color=COLORS["scat"],
                    ha="left", va="center")
    # secret interactions: the 4 x 4's scalar with Majorana neutrinos, on all three relics
    ax = axes[2]
    R = rows["A"][0] + rows["A"][1] + rows["A"][2]
    total = R[:, :5].sum(axis=1)
    idx = [cols["A"].index(q) for q in si_mfp.INTERFERENCE if q in cols["A"]]
    ax.plot(EG, si_mfp.mean_free_path_mpc(total - R[:, idx].sum(axis=1)), color="#ae2012", lw=1.5, zorder=4)
    ax.plot(EG, si_mfp.mean_free_path_mpc(total), color="k", lw=2.0, zorder=5)
    for q, color in (("s_channel", "#005f73"), ("t_and_u", "#ee9b00"), ("phi_phi_pairs", "#ca6702")):
        ax.plot(EG, si_mfp.mean_free_path_mpc(R[:, cols["A"].index(q)]), color=color, lw=1.3)
    # the schematic arrows from the dip (the narrow-width s channel): larger M along lambda ~ E, larger g down
    i = int(np.argmax(total))                      # the arrows on the deepest dip (the resonance on the relic nu_3)
    to_axes = ax.transData + ax.transAxes.inverted()
    x0, y0 = to_axes.transform((EG[i], si_mfp.C_CM_S / total[i] / si_mfp.MPC_CM))
    dd = np.array([1.0 / np.log10(si_mfp.E_FIG_MAX / si_mfp.E_FIG_MIN), 1.0 / np.log10(y_hi / y_lo)])
    arrow = dict(arrowstyle="-|>", lw=1.5, color="0.15", mutation_scale=16, shrinkA=0, shrinkB=0)
    tl = dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none")
    ax.annotate("", xy=(x0 + 0.02 + dd[0], y0 - 0.025 + dd[1]), xytext=(x0 + 0.02, y0 - 0.025),
                xycoords="axes fraction", textcoords="axes fraction", arrowprops=arrow, zorder=8)
    ax.text(x0 + 0.04 + 0.6 * dd[0], y0 - 0.068 + 0.6 * dd[1], r"Larger $M$", transform=ax.transAxes, ha="center",
            va="top", fontsize=16, color="0.15", bbox=tl, zorder=7)
    ax.annotate("", xy=(x0, y0 - 0.115), xytext=(x0, y0 - 0.02), xycoords="axes fraction", textcoords="axes fraction",
                arrowprops=arrow, zorder=8)
    ax.text(x0 - 0.02, y0 - 0.07, r"Larger $g$", transform=ax.transAxes, ha="right", va="center", fontsize=16,
            color="0.15", bbox=tl, zorder=7)
    axes[0].text(0.04, si_mfp.HUBBLE_MPC * 10 ** 0.3, r"Hubble length, $c/H_0$", fontsize=15, color="0.3",
                 ha="left", va="bottom", transform=blended_transform_factory(axes[0].transAxes, axes[0].transData))
    for ax in axes:
        ax.axhline(si_mfp.HUBBLE_MPC, color="0.35", lw=1.2, ls=(0, (5, 2.5)), zorder=1)
        ax.xaxis.set_major_locator(FixedLocator([1e3, 1e4, 1e5, 1e6, 1e7]))
        ax.xaxis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10)))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.yaxis.set_major_locator(FixedLocator([1e-5, 1e0, 1e5, 1e10, 1e15]))
        ax.yaxis.set_minor_locator(FixedLocator(10.0 ** np.arange(-8, 16)))
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.tick_params(labelsize=18)
    ylab = axes[0].set_ylabel("Mean free path or decay length\n" r"at $z = 0$, $c/\Gamma$ [Mpc]", fontsize=22)  # decays named by their term
    xlab = common_xlabel(fig, axes, r"Neutrino energy, $E$ [GeV]")
    # the y label starts level with the baseline of the x label, so that it does not reach below it; it keeps its
    # distance from the tick labels
    fig.canvas.draw()
    ren, inv = fig.canvas.get_renderer(), fig.transFigure.inverted()
    x_right = inv.transform(ylab.get_window_extent(ren).p1)[0]
    # the x label's descent from the renderer's public method (Text._get_layout, private, changed in matplotlib 3.11);
    # ismath as matplotlib decides it (Text._preprocess_math)
    box, text = xlab.get_window_extent(ren), xlab.get_text()
    ismath = "TeX" if xlab.get_usetex() else ("$" in text)
    descent = ren.get_text_width_height_descent(text, xlab.get_fontproperties(), ismath=ismath)[2]
    y_bottom = float(inv.transform(np.array([[float(box.x0), float(box.y0) + float(descent)]]))[0, 1])
    ylab.set(ha="left", va="bottom", rotation_mode="anchor")
    axes[0].yaxis.set_label_coords(x_right, y_bottom, transform=fig.transFigure)
    L = lambda color, lw, label: plt.Line2D([], [], color=color, lw=lw, label=label)
    handles = [L(COLORS["nu2"], 2.0, r"Decay of $\nu_2$"), L(COLORS["nu3"], 2.0, r"Decay of $\nu_3$"),
               L(COLORS["scat"], 2.0, r"Scatterings of $\nu_3$ on the relics"),
               L("k", 2.0, r"Total (secret interactions, $\nu_3$ on the relics)"),
               L("#ae2012", 1.5, "Total without interference"), L("#005f73", 1.3, r"$s$ channel alone"),
               L("#ee9b00", 1.3, r"$t$ and $u$ channels alone"), L("#ca6702", 1.3, "Pair production alone")]
    # the examples above their panels, in rounded boxes as wide as the panels, black-edged
    from matplotlib.patches import FancyBboxPatch
    fig.canvas.draw()
    ren, inv = fig.canvas.get_renderer(), fig.transFigure.inverted()
    gap, pad = 0.03, 0.012
    texts = []
    for ax, title in zip(axes, titles):
        pos = ax.get_position()
        texts.append(fig.text(0.5 * (pos.x0 + pos.x1), pos.y1 + gap + pad, title, ha="center", va="bottom",
                              fontsize=16, linespacing=1.3, multialignment="center", zorder=3))
    fig.canvas.draw()
    top = max(inv.transform(t.get_window_extent(ren).p1)[1] for t in texts) + pad
    for ax in axes:
        pos = ax.get_position()
        fig.patches.append(FancyBboxPatch((pos.x0, pos.y1 + gap), pos.x1 - pos.x0, top - pos.y1 - gap,
                                          boxstyle="round,pad=0,rounding_size=0.012", transform=fig.transFigure,
                                          facecolor="white", edgecolor="black", lw=1.0, zorder=2,
                                          mutation_aspect=fig.get_figwidth() / fig.get_figheight()))
    x0, x1 = axes[0].get_position().x0, axes[-1].get_position().x1
    leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(x0, 0.995, x1 - x0, 0), mode="expand",
                     borderaxespad=0.0, ncol=4, fontsize=16, frameon=True, framealpha=1, edgecolor="black",
                     handlelength=2.4)
    leg.get_frame().set_linewidth(1.0)
    return fig
