"""The energy spectra of the neutrinos that each process returns, one panel per family of mediators (Fig. 4 of
the paper), for an incident nu_3, with the examples of the mean-free-path figure (Fig. 5).

The quantity is dN/dx, the number of neutrinos that come out of one process per unit x = E_out / E_in; its integral
is the number of neutrinos per process.

* L_e - L_mu and the dark portal: the daughter of a decay nu_3 -> nu_j + mediator, summed over j with the branching
  ratios, split into the daughter that keeps the helicity (a neutrino) and the one that flips it (an antineutrino;
  Majorana neutrinos). One neutrino per decay; the mediator takes 1 - x. The scatterings on the relics turn nu_3 into
  nu_1 or nu_2 at the same energy, x = 1 (drawn as an arrow).
* Secret interactions (a scalar, Majorana neutrinos, M = 10 MeV, g = 0.18, coupled to nu_tau): the products of one
  collision of nu_3 on a relic nu_3 at rest, at s = 10 M^2, each channel as if it acted alone: the s channel, the t and
  u channels, pair production. Interferences, which have no spectrum of their own, are left out.

The spectra are in data/secondary_spectra.json.
"""

from __future__ import annotations

import numpy as np
from plotting import mean_free_paths as mf


X = np.linspace(0.0, 1.0, 2001)
COLORS = {"decay": mf.COLORS["nu3"], "scat": mf.COLORS["scat"], "s": "#005f73", "tu": "#ee9b00", "pairs": "#ca6702"}


def load():
    """The spectra, by name (data/secondary_spectra.json)."""
    from plotting import data as store
    return store.arrays("secondary_spectra")


def figure():
    """One row, three panels (the examples of the mean-free-path figure): dN/dx versus x, linear axes, the
    headers as that figure's."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
    from plotting.style import PANEL

    d = load()
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(3 * 1.05 * PANEL[0], 1.2 * PANEL[1]))
    fig.subplots_adjust(left=0.075, right=0.99, top=0.70, bottom=0.13, wspace=0.05)
    y_hi = 20.0
    for ax, (key, model, M, g) in zip(axes[:2], mf.EXAMPLES):
        keep, flip = d[f"{key}_keep"], d[f"{key}_flip"]
        ax.plot(X, keep, color=COLORS["decay"], lw=2.0)
        ax.plot(X, flip, color=COLORS["decay"], lw=2.0, ls=(0, (5, 2.5)))
        ax.plot(X, keep + flip, color="0.35", lw=1.4, ls=(0, (1, 1.5)))
        ax.annotate("", xy=(0.975, 4.0), xytext=(0.975, 1.2e-2), arrowprops=dict(arrowstyle="-|>", lw=2.0,
                    color=COLORS["scat"], mutation_scale=18, shrinkA=0, shrinkB=0))
        ax.text(0.945, 7.0, "Scatterings on the relics: $\\nu_3$ turns\n"
                r"into $\nu_1$ or $\nu_2$, keeping its energy", color=COLORS["scat"], fontsize=15, ha="right",
                va="center")
    si = {k[3:]: v for k, v in d.items() if k.startswith("si_")}
    ax = axes[2]
    for k in ("s", "tu", "pairs"):
        ax.plot(X, si[k], color=COLORS[k], lw=2.0)
    for ax in axes:
        ax.set_xlim(0.0, 1.0)
        ax.set_yscale("log")
        ax.set_ylim(1e-2, y_hi)
        ax.tick_params(labelsize=18)
        ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
        ax.set_xticks(np.arange(0.05, 1.0, 0.05), minor=True)
        ax.yaxis.set_major_locator(FixedLocator([1e-2, 1e-1, 1e0, 1e1]))
        ax.yaxis.set_minor_locator(FixedLocator([k * 10.0 ** e for e in (-2, -1, 0, 1) for k in range(2, 10)]))
        ax.yaxis.set_minor_formatter(NullFormatter())
        # "1" for 10^0
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: "1" if abs(v - 1.0) < 1e-9
                                                   else r"$10^{%d}$" % int(round(np.log10(v)))))
    axes[0].set_ylabel(r"Neutrinos returned, $dN/dx$", fontsize=22)
    mf.common_xlabel(fig, axes, r"Energy fraction, $x = E_{\rm out}/E_{\rm in}$")
    titles = ["$L_e - L_\\mu$; decay of $\\nu_3$\n" r"$M = 10^{-20}$ eV, $g' = 10^{-21}$",
              "Dark portal, coupled to $\\nu_\\tau$; decay of $\\nu_3$\n"
              r"$M = 10^{-3}$ eV, $g_D |U_{\tau 4}|^2 = 5.6 \times 10^{-7}$",
              "Secret interactions, Majorana $\\nu$, scalar $\\phi$ on $\\nu_\\tau$\n"
              r"$M$ = 10 MeV, $g = 0.18$; $\nu_3$ on relic $\nu_3$, $s = 10\,M^2$"]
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
    L = lambda **kw: plt.Line2D([], [], **kw)
    handles = [L(color=COLORS["decay"], lw=2.0, label="Daughter that keeps its helicity (neutrino)"),
               L(color=COLORS["decay"], lw=2.0, ls=(0, (5, 2.5)), label="Daughter that flips it (antineutrino)"),
               L(color="0.35", lw=1.4, ls=(0, (1, 1.5)), label="Both daughters"),
               L(color=COLORS["s"], lw=2.0, label=r"$s$ channel alone"),
               L(color=COLORS["tu"], lw=2.0, label=r"$t$ and $u$ channels alone"),
               L(color=COLORS["pairs"], lw=2.0, label="Pair production alone")]
    x0, x1 = axes[0].get_position().x0, axes[-1].get_position().x1
    leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(x0, 0.995, x1 - x0, 0), mode="expand",
                     borderaxespad=0.0, ncol=3, fontsize=16, frameon=True, framealpha=1, edgecolor="black",
                     handlelength=2.4)
    leg.get_frame().set_linewidth(1.0)
    return fig
