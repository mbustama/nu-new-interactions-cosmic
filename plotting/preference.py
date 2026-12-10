"""How much present IceCube data prefer a new mediator to no new interaction (Fig. I.1 of the paper).

Per mass, the preference is the chi^2 without a new interaction minus the lowest chi^2 over the coupling, for
IceCube's flavor composition and spectrum, with the source composition fitted. One example per family, in the
families' line styles. The numbers are in data/preference.json.
"""

from __future__ import annotations

#: (plane, label, line style): one example per family.
FAMILIES = [("le_lmu_mev", r"$L_e - L_\mu$", (0, (5, 2.5))),
            ("dp_tau_mev", r"Dark portal, $\nu_\tau$", "-"),
            ("si_scalar_majorana_tau", r"Secret, scalar, $\nu_\tau$", (0, (1, 1.3)))]
XLIM, YLIM = (4.5, 7.5), (0.0, 5.0)  # stop at 5
SIGMAS = (1, 2)


def load():
    """{data set: {model plane: (log10 M array, preference array, log10 g at the lowest chi^2)}}, masses ascending."""
    from plotting import data as store
    out = {}
    for name, v in store.arrays("preference").items():
        ds, plane, q = name.split("/")
        out.setdefault(ds, {}).setdefault(plane, {})[q] = v
    return {ds: {p: (r["log10_mass_eV"], r["preference"], r["log10_coupling_best"]) for p, r in planes.items()}
            for ds, planes in out.items()}


def figure():
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from plotting.style import DATASETS, PANEL, log10_axis, ticks
    curves = load()
    fig, ax = plt.subplots(figsize=(1.45 * PANEL[0], 1.45 * PANEL[0]))
    fig.subplots_adjust(left=0.15, right=0.97, top=0.86, bottom=0.12)
    present = [d for d in DATASETS if d[0] in curves]
    for ds, _, color in present:
        for plane, _, ls in FAMILIES:
            x, p, _ = curves[ds][plane]
            ax.plot(x, p, color=color, ls=ls, lw=2.0)
    # local significance at one mass, one parameter (the coupling): Delta chi^2 = n^2 for n sigma
    for n in SIGMAS:
        ax.axhline(n * n, color="0.4", lw=1.1, ls=(0, (1, 2)), zorder=1)
        ax.text(XLIM[1] - 0.05, n * n + 0.1, rf"${n}\sigma$", fontsize=15, color="0.3", ha="right", va="bottom")
    ax.set_xlim(*XLIM)
    ax.set_ylim(*YLIM)
    ticks(ax, (0.5, 0.125), (1, 0.25))
    log10_axis(ax, "x", step=1, minor="subs")
    ax.set_xlabel(r"Mediator mass, $M$ [eV]")
    ax.set_ylabel(r"Preference for a new interaction, $\Delta\chi^2$")
    # above the panel: with the axis stopping at 5, no corner inside is free of curves
    box = dict(loc="lower left", bbox_to_anchor=(0.0, 1.02, 1.0, 0.0), mode="expand", fontsize=13, frameon=True,
               framealpha=1, edgecolor="black", borderaxespad=0.0)
    if len(present) == 1:
        # one data set: it names the legend, and the families take one row in its color
        hd = [Line2D([], [], color=present[0][2], lw=2.0, ls=ls, label=lab) for _, lab, ls in FAMILIES]
        leg = ax.legend(handles=hd, ncol=3, title=present[0][1], title_fontsize=13, handlelength=2.2,
                        columnspacing=1.0, **box)
    else:
        hd = [Line2D([], [], color=c, lw=2.5, label=lab) for _, lab, c in present]
        hd += [Line2D([], [], color="none", label=" ")]  # keeps the data sets in one column, the families in the other
        hd += [Line2D([], [], color="0.15", lw=2.0, ls=ls, label=lab) for _, lab, ls in FAMILIES]
        leg = ax.legend(handles=hd, ncol=2, **box)
    leg.get_frame().set_linewidth(1.0)
    return fig
