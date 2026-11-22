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
            ("icecube_mese_dr2_events", "Today: IceCube MESE events + DR2 tracks", "#ee9b00"),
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


def ticks(ax, x, y):
    """Major and minor tick spacings: x = (major, minor), y = (major, minor)."""
    from matplotlib.ticker import MultipleLocator
    ax.xaxis.set_major_locator(MultipleLocator(x[0]))
    ax.xaxis.set_minor_locator(MultipleLocator(x[1]))
    ax.yaxis.set_major_locator(MultipleLocator(y[0]))
    ax.yaxis.set_minor_locator(MultipleLocator(y[1]))
