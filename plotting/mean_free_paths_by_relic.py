"""The mean free path of an incident nu_3 on the relic neutrinos, for the four models of secret interactions, by
relic mass state and by channel (Fig. E.1 of the paper).

Rows: the relic nu_1, nu_2, nu_3, and all three. Columns: scalar phi with Majorana nu (A), vector V with Majorana nu
(B), scalar with Dirac nu (C), vector with Dirac nu (D). The quantity is c / Gamma in Mpc at z = 0, for E from 1 TeV to
100 PeV, with the rate averaged over the relics' momenta,
    Gamma(E) = n int d(eps) rho(eps) sigma(s = 2 E eps),
where n = 3 zeta(3) T^3 / (4 pi^2) is the density per helicity and mass state, eps = E_p - p cos(theta), and sigma is
summed over the relic's spin and the final states. Dirac relics: the scalar takes n int [rho_L sigma_L + rho_R sigma_R];
the vector, n int rho_L sigma(Majorana).

Benchmark, the same in every panel: the coupling g diag(0, 0, 1) in the flavor basis (coupled to nu_tau), g = 1e-3,
M = 1 MeV, m_1 = 1e-6 eV, normal ordering, the NuFIT 6.1 mixing, T = 1.676389e-4 eV. Thermal broadening is included
in every channel; redshift is not (z = 0). The rates are in data/mean_free_paths_by_relic.json.
"""

from __future__ import annotations

import numpy as np


C_CM_S, MPC_CM = 2.99792458e10, 3.0856775814913673e24
HUBBLE_MPC = 2.99792458e5 / 67.4   # c / H_0, H_0 = 67.4 km/s/Mpc (the code's Planck 2018 value)
E_FIG_MIN, E_FIG_MAX = 1e12, 1e17   # eV
INTERFERENCE = ("s_x_t_u_interference", "s_x_t_interference", "t_x_u_interference")
MODELS = "ABCD"
MODEL_LABELS = {"A": r"Scalar $\phi$, Majorana $\nu$", "B": r"Vector $V$, Majorana $\nu$",
                "C": r"Scalar $\phi$, Dirac $\nu$", "D": r"Vector $V$, Dirac $\nu$"}


def n_collision_channels(key, cols):
    """The columns that are collision channels (C then carries the active and sterile neutrinos produced)."""
    return 5 if key == "C" else len(cols)


def mean_free_path_mpc(rate):
    """c / Gamma in Mpc (NaN where the rate is not positive)."""
    rate = np.asarray(rate, dtype=float)
    return np.where(rate > 0, C_CM_S / np.where(rate > 0, rate, 1.0) / MPC_CM, np.nan)


def load(name="mean_free_paths_by_relic", prefix=""):
    """E (eV), rows[model][relic 0..2] (s^-1, channel by channel), cols[model], masses (eV), from data/<name>.json
    (its arrays whose names start with `prefix`)."""
    from plotting import data as store
    d = {k[len(prefix):]: v for k, v in store.arrays(name).items() if k.startswith(prefix)}
    present = [k for k in MODELS if f"{k}_columns" in d]
    rows = {k: {r: d[f"{k}_relic{r + 1}"] for r in range(3)} for k in present}
    cols = {k: [str(c) for c in d[f"{k}_columns"]] for k in present}
    return d["E_eV"], rows, cols, d["masses_eV"]


def figure():
    """The 4 x 4 figure (rows: relic nu_1, nu_2, nu_3, all three; columns: the models), in this layout:
    square once trimmed (save with bbox_inches='tight', pad_inches=0.05), y from 0.1 to 1e15 Mpc, the
    legend across the top as wide as the panels, model labels above the columns, relic labels left of the rows, the
    Hubble length labelled in the top row's second panel, schematic arrows in the first panel."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, LogLocator, NullFormatter
    from matplotlib.transforms import blended_transform_factory
    from plotting.style import PANEL

    E, rows, cols, masses = load()
    y_lo, y_hi = 1e-1, 1e15
    drawn = [(("s_channel",), r"$s$ channel alone", "#005f73"),
             (("t_and_u", "t_channel_nu_nubar", "t_and_u_nu_nu"), r"$t$ and $u$ channels alone", "#ee9b00"),
             (("phi_phi_pairs", "VV_pairs"), "Pair production alone", "#ca6702")]
    box = dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="black", lw=0.8)
    EG = E / 1e9
    side = 4 * 1.05 * PANEL[0]
    fig, axes = plt.subplots(4, 4, sharex=True, sharey=True, figsize=(side, 0.981 * side))   # square once trimmed
    fig.subplots_adjust(left=0.105, right=0.99, top=0.925, bottom=0.06, hspace=0.05, wspace=0.05)
    for c, k in enumerate(MODELS):
        nch = n_collision_channels(k, cols[k])
        for r in range(4):
            ax = axes[r, c]
            R = rows[k][r] if r < 3 else rows[k][0] + rows[k][1] + rows[k][2]
            total = R[:, :nch].sum(axis=1)
            idx = [cols[k].index(q) for q in INTERFERENCE if q in cols[k]]
            ax.axhline(HUBBLE_MPC, color="0.35", lw=1.2, ls=(0, (5, 2.5)), zorder=1)
            ax.plot(EG, mean_free_path_mpc(total - R[:, idx].sum(axis=1)), color="#ae2012", lw=1.5, zorder=4)
            ax.plot(EG, mean_free_path_mpc(total), color="k", lw=2.0, zorder=5)
            for qs, label, color in drawn:
                j = [cols[k].index(q) for q in qs if q in cols[k]]
                ax.plot(EG, mean_free_path_mpc(R[:, j].sum(axis=1)), color=color, lw=1.3)
            ax.tick_params(labelsize=18)
    relic_names = [rf"Relic $\nu_{r + 1}$, $m_{r + 1}$ = " + (r"$10^{-6}$ eV" if masses[r] < 1e-5 else
                                                              f"{masses[r] * 1e3:.3g} meV") for r in range(3)]
    for ax in axes.flat:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(E_FIG_MIN / 1e9, E_FIG_MAX / 1e9)
        ax.set_ylim(y_lo, y_hi)
        ax.xaxis.set_major_locator(FixedLocator([1e3, 1e4, 1e5, 1e6, 1e7]))
        ax.xaxis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10)))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.yaxis.set_major_locator(FixedLocator([1e0, 1e5, 1e10]))      # none where the panels meet
        ax.yaxis.set_minor_locator(FixedLocator(10.0 ** np.arange(-1, 16)))
        ax.yaxis.set_minor_formatter(NullFormatter())
    # the Hubble length, labelled once: below its line, near the left end, in the top row's second panel
    ax = axes[0, 1]
    ax.text(0.03, HUBBLE_MPC / 10 ** 0.35, "Hubble length,\n" + rf"$c/H_0$ = {HUBBLE_MPC:.0f} Mpc",
            transform=blended_transform_factory(ax.transAxes, ax.transData), ha="left", va="top", fontsize=16,
            color="0.3", linespacing=1.15)
    # schematic arrows in the first panel, from its dip (the narrow-width s channel): a larger M moves it along
    # lambda ~ E (E_res and lambda_min both ~ M^2), a larger g straight down (lambda_min ~ 1 / g^2)
    ax = axes[0, 0]
    total = rows["A"][0][:, :5].sum(axis=1)
    i = int(np.argmax(total))
    to_axes = ax.transData + ax.transAxes.inverted()
    x0, y0 = to_axes.transform((EG[i], C_CM_S / total[i] / MPC_CM))
    d = np.array([1.0 / np.log10(E_FIG_MAX / E_FIG_MIN), 1.0 / np.log10(y_hi / y_lo)])
    arrow = dict(arrowstyle="-|>", lw=1.5, color="0.15", mutation_scale=16, shrinkA=0, shrinkB=0)
    lab = dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none")
    ax.annotate("", xy=(x0 + 0.02 + d[0], y0 - 0.025 + d[1]), xytext=(x0 + 0.02, y0 - 0.025),
                xycoords="axes fraction", textcoords="axes fraction", arrowprops=arrow, zorder=8)
    ax.text(x0 + 0.04 + 0.6 * d[0], y0 - 0.068 + 0.6 * d[1], r"Larger $M$", transform=ax.transAxes, ha="center",
            va="top", fontsize=16, color="0.15", bbox=lab, zorder=7)
    ax.annotate("", xy=(x0, y0 - 0.115), xytext=(x0, y0 - 0.02), xycoords="axes fraction", textcoords="axes fraction",
                arrowprops=arrow, zorder=8)
    ax.text(x0 - 0.02, y0 - 0.07, r"Larger $g$", transform=ax.transAxes, ha="right", va="center", fontsize=16,
            color="0.15", bbox=lab, zorder=7)
    # the axis labels just outside the tick labels (measured on the drawn figure)
    fig.canvas.draw()
    ren, inv = fig.canvas.get_renderer(), fig.transFigure.inverted()
    y_ticks = min(inv.transform(ax.get_tightbbox(ren).p0)[1] for ax in axes[-1])
    x_ticks = min(inv.transform(ax.get_tightbbox(ren).p0)[0] for ax in axes[:, 0])
    grid_x = 0.5 * (axes[0, 0].get_position().x0 + axes[0, -1].get_position().x1)
    grid_y = 0.5 * (axes[-1, 0].get_position().y0 + axes[0, 0].get_position().y1)
    fig.text(grid_x, y_ticks - 0.004, r"Neutrino energy, $E$ [GeV]", ha="center", va="top", fontsize=24)
    # the models above their columns, the relics left of their rows (outside the panels), then the y label
    for c, k in enumerate(MODELS):
        pos = axes[0, c].get_position()
        fig.text(0.5 * (pos.x0 + pos.x1), pos.y1 + 0.006, MODEL_LABELS[k], ha="center", va="bottom", fontsize=18,
                 bbox=box)
    relic_texts = []
    for r, name in enumerate(relic_names + ["All three relics"]):
        pos = axes[r, 0].get_position()
        relic_texts.append(fig.text(x_ticks - 0.006, 0.5 * (pos.y0 + pos.y1), name, rotation=90, ha="right",
                                    va="center", fontsize=18, bbox=box))
    fig.canvas.draw()
    x_relics = min(inv.transform(t.get_bbox_patch().get_window_extent(ren).p0)[0] for t in relic_texts)
    fig.text(x_relics - 0.010, grid_y, r"Mean free path of $\nu_3$, $c/\Gamma$ [Mpc]", rotation=90, ha="right",
             va="center", fontsize=24)
    handles = [plt.Line2D([], [], color="k", lw=2.0, label="Total (this work)"),
               plt.Line2D([], [], color="#ae2012", lw=1.5, label="Total without interference")]
    handles += [plt.Line2D([], [], color=color, lw=1.3, label=label) for _, label, color in drawn]
    # the legend spans the panels exactly: from the first column's left edge to the last column's right edge
    x0, x1 = axes[0, 0].get_position().x0, axes[0, -1].get_position().x1
    leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(x0, 0.997, x1 - x0, 0), mode="expand",
                     borderaxespad=0.0, ncol=len(handles), fontsize=18, frameon=True, framealpha=1,
                     edgecolor="black", handlelength=2.6,
                     title=rf"Secret interactions: $\nu_3$ on relic neutrinos at $z = 0$, with $M$ = 1 MeV, "
                           rf"$g = 10^{{-3}}$ (coupled to $\nu_\tau$), $m_1 = 10^{{-6}}$ eV, normal ordering",
                     title_fontsize=20)
    leg.get_frame().set_linewidth(1.0)
    return fig
