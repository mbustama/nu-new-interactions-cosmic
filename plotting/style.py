"""The style the paper's figures are drawn in: ``matplotlibrc`` in this folder, and the colors and names of the
data sets.

Text is set with LaTeX in Palatino, so drawing the figures as in the paper needs a LaTeX installation with the
psnfss fonts. Without LaTeX, the text falls back to matplotlib's own rendering, in a serif font.
"""

from __future__ import annotations

import os
import re
import shutil

import matplotlib

#: The matplotlibrc of the paper's figures.
RC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "matplotlibrc")
#: One panel, in inches (the matplotlibrc's figure size).
PANEL = (5.0, 4.75)
#: The data sets, as every figure names and colors them: the name in data/, the legend's label, the color.
DATASETS = [("icecube_mese_flavor_spectrum", "Today: IceCube MESE flavor + spectrum", "#9b2226"),
            ("projected_eight_telescopes", "Projected: eight telescopes, 10 yr each", "#0a9396")]


def use() -> None:
    """Draw every later figure in the paper's style."""
    matplotlib.rc_file(RC)
    if shutil.which("latex") is None:      # matplotlib's own text, in a serif font that has every glyph
        matplotlib.rcParams.update({"text.usetex": False, "font.serif": ["DejaVu Serif"],
                                    "mathtext.fontset": "dejavuserif"})


def pct() -> str:
    """A percent sign that survives the text renderer in use (LaTeX reads a bare one as a comment)."""
    return r"\%" if matplotlib.rcParams["text.usetex"] else "%"


def tex(text: str) -> str:
    """Plain text made safe for the renderer in use: under LaTeX, _ % & # escaped outside $...$."""
    if not matplotlib.rcParams["text.usetex"]:
        return text
    parts = text.split("$")
    for k in range(0, len(parts), 2):
        parts[k] = re.sub(r"(?<!\\)([_%&#])", r"\\\1", parts[k])
    return "$".join(parts)


def tint(color, amount=0.55):
    """`color` mixed with white: the fill of a data set's region."""
    from matplotlib.colors import to_rgb
    return tuple(1.0 - (1.0 - c) * (1.0 - amount) for c in to_rgb(color))


def unity_label(axis):
    """On a log axis, label the decades 10^n, and 10^0 as "1"; other major ticks unlabeled."""
    import numpy as np
    from matplotlib.ticker import FuncFormatter

    def fmt(v, _):
        if v <= 0:
            return ""
        n = np.log10(v)
        if abs(n - round(n)) > 1e-9:
            return ""
        return "1" if round(n) == 0 else r"$10^{%d}$" % int(round(n))
    axis.set_major_formatter(FuncFormatter(fmt))


def log10_axis(ax, which="x", step=5, minor="decades"):
    """An axis drawn in log10 coordinates made to read as a log axis: major ticks every `step` decades labeled 10^n
    ("1" for n = 0); minor ticks at every decade (minor="decades") or at 2..9 times each decade (minor="subs", for
    narrow ranges). Call after the axis limits are set; the plotted data stay in log10 coordinates."""
    import numpy as np
    from matplotlib.ticker import FixedLocator, FuncFormatter, MultipleLocator
    axis = ax.xaxis if which == "x" else ax.yaxis
    lo, hi = sorted(ax.get_xlim() if which == "x" else ax.get_ylim())
    axis.set_major_locator(MultipleLocator(step))
    if minor == "subs":
        pos = [n + np.log10(k) for n in range(int(np.floor(lo)), int(np.ceil(hi)) + 1) for k in range(1, 10)]
        axis.set_minor_locator(FixedLocator([v for v in pos if lo - 1e-9 <= v <= hi + 1e-9]))
    else:
        axis.set_minor_locator(MultipleLocator(1))
    axis.set_major_formatter(FuncFormatter(
        lambda v, _: "1" if abs(v) < 1e-9 else (r"$10^{%d}$" % int(round(v)) if abs(v - round(v)) < 1e-9 else "")))


def ticks(ax, x, y):
    """Major and minor tick spacings: x = (major, minor), y = (major, minor)."""
    from matplotlib.ticker import MultipleLocator
    ax.xaxis.set_major_locator(MultipleLocator(x[0]))
    ax.xaxis.set_minor_locator(MultipleLocator(x[1]))
    ax.yaxis.set_major_locator(MultipleLocator(y[0]))
    ax.yaxis.set_minor_locator(MultipleLocator(y[1]))
