"""Read the repository's data files (``data/``).

* ``data/limits.json``: every 95% C.L. limit of the paper, mass by mass; :func:`limits` reads it.
* ``data/chi2/<model>__<mass range>__<data set>__<composition>.json``: the chi^2 grid of one plane;
  :func:`plane` reads it.
* ``data/<figure>.json``: the numbers of one figure. Arrays are stored as ``{"dtype": ..., "values": nested
  lists}``, with ``null`` for a value that is not a number; :func:`arrays` returns them as NumPy arrays.
"""

from __future__ import annotations

import gzip
import json
import os
from functools import lru_cache

import numpy as np

#: The data files, next to this package.
DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")


@lru_cache(maxsize=None)
def _text(path: str) -> str:
    if not os.path.exists(path) and os.path.exists(path + ".gz"):      # the largest files are compressed
        with gzip.open(path + ".gz", "rt") as fh:
            return fh.read()
    with open(path) as fh:
        return fh.read()


def load(name: str) -> dict:
    """One data file, as stored; ``name`` without ``.json``, e.g. ``"limits"`` or ``"chi2/le_lmu__mev__..."``."""
    return json.loads(_text(os.path.join(DATA, name + ".json")))


def array(stored):
    """A stored array as a NumPy array (``null`` becomes NaN in a float array)."""
    return np.array(stored["values"], dtype=stored["dtype"])


def arrays(name: str) -> dict:
    """The arrays of one figure's file, by name."""
    return {k: array(v) for k, v in load(name)["arrays"].items()}


def limits() -> dict:
    """``data/limits.json``'s limits: [model][data set][composition] -> {"masses": [...], "not_modelled": {...}}."""
    return load("limits")["limits_95cl"]


def plane(model: str, mass_range: str, data_set: str, composition: str):
    """The chi^2 grid of one plane, or None where there is none.

    Args:
        model: E.g. ``"le_lmu"``, ``"dp_tau"`` or ``"si_scalar_majorana_tau"``.
        mass_range: ``"ultralight"`` or ``"mev"``.
        data_set: ``"icecube_mese_flavor_spectrum"`` or ``"projected_eight_telescopes"``.
        composition: ``"pion"`` or ``"fitted"``.
    """
    if mass_range not in ("ultralight", "mev") or composition not in ("pion", "fitted") \
            or data_set not in ("icecube_mese_flavor_spectrum", "projected_eight_telescopes"):
        raise ValueError(f"no such plane: {mass_range!r}, {data_set!r}, {composition!r}")
    name = f"chi2/{model}__{mass_range}__{data_set}__{composition}"
    path = os.path.join(DATA, name + ".json")
    return load(name) if os.path.exists(path) or os.path.exists(path + ".gz") else None
