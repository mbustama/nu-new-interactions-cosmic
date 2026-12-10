"""The existing bounds that the paper's figures draw, read from ``data/existing_bounds.json``.

Each bound has a key, a label, its source (an INSPIRE key), a kind, and the models whose figures draw it:

* ``curve``: excluded above the curve (region ``above``), or inside it (region ``inside``, a closed outline);
* ``vertical`` and ``equilibrium_block``: big-bang nucleosynthesis, drawn as excluded below a mass and above 10 times
  our estimate of the coupling that brings the mediator into equilibrium with the neutrinos
  (:func:`equilibrium_block`, :func:`zd_equilibrium_coupling`);
* ``value_band``: excluded above a coupling over a band of masses.

The laboratory limits on :math:`L_e - L_\\mu` and :math:`L_e - L_\\tau` above 0.2 MeV come from DarkCast's recast
(gitlab.com/darkcast/releases), which is GPL-2+ and not copied here: :func:`darkcast` reads them from a DarkCast
folder, given by the environment variable ``DARKCAST``. Without it the figures leave them out.
"""

from __future__ import annotations

import glob
import os
import warnings

import numpy as np

from plotting import data

#: The bounds by key, as stored, in the order the paper's code holds them.
BOUNDS = {k: dict(v, draw=True) for k, v in data.load("existing_bounds")["bounds"].items()}

#: The BBN + Planck bound on a vector in equilibrium with the neutrinos (Sabti et al., arXiv:1910.01649): heavier
#: than 8.3 MeV.
SABTI_VECTOR_MEV = 8.3
#: The Hubble rate at T = 2 MeV (g* = 10.75), in eV.
H_2MEV_EV = 1.8e-15

#: The folder of a DarkCast download (its recast limits under recast/limits/), and DarkCast's name of each model.
DARKCAST = os.environ.get("DARKCAST", "")
DARKCAST_MODEL = {"le_lmu": "Le-Lmu_boson", "le_ltau": "Le-Ltau_boson"}


def for_model(model: str) -> list:
    """The keys of the bounds drawn on `model`'s figures (``"le_lmu"``, ``"si_scalar_majorana_tau"``, ...)."""
    return [k for k, b in BOUNDS.items() if model in b["models"]]


def load(key: str, model: str = None):
    """(M [eV], coupling) arrays of bound `key` on `model`'s figure; KeyError if it has no curve there."""
    c = BOUNDS[key]["curves"][model]
    return 10.0 ** np.asarray(c["log10_mass_eV"], dtype=float), 10.0 ** np.asarray(c["log10_coupling"], dtype=float)


def zd_equilibrium_coupling(M_eV, margin=10.0):
    """Our estimate of the smallest coupling g that brings a mediator of mass M into equilibrium with the neutrinos by
    T = 2 MeV, times `margin`: the smaller of (i) inverse decays, rate ~ Gamma M / (3T) with Gamma = g^2 M / (24 pi),
    so g^2 > 72 pi T H / M^2; (ii) pair processes nu nubar -> X X, rate ~ 0.09 T^3 g^4 ln(s/M^2) / (8 pi s) with
    s ~ 20 T^2 and ln ~ 20, so g^4 > H / (0.0036 T). An order-of-magnitude estimate."""
    T = 2e6
    M = np.asarray(M_eV, dtype=float)
    g_id = np.sqrt(72.0 * np.pi * T * H_2MEV_EV) / M
    g_pp = (H_2MEV_EV / (0.0036 * T)) ** 0.25
    return margin * np.minimum(g_id, g_pp)


def equilibrium_block(m_max_eV, log10_M):
    """Lower edge log10(g) of a BBN bound at the masses log10_M (NaN above m_max_eV): 10 times the equilibrium
    coupling."""
    log10_M = np.asarray(log10_M, dtype=float)
    edge = np.log10(zd_equilibrium_coupling(10.0 ** log10_M))
    return np.where(log10_M <= np.log10(m_max_eV), edge, np.nan)


def darkcast(model: str) -> list:
    """[(experiment, M [eV], g_lower, g_upper or None)] of DarkCast's recast limits for `model`, read from the folder
    in ``DARKCAST``; [] without it. The excluded region of each lies between its lower and upper curves (above the
    lower one where there is no upper)."""
    d = os.path.join(DARKCAST, "recast", "limits", DARKCAST_MODEL.get(model, ""))
    out = []
    if not DARKCAST or not os.path.isdir(d):
        return out
    for f in sorted(glob.glob(os.path.join(d, "*.lmt"))):
        with open(f) as fh:
            cols = fh.readline().lstrip("#").split()
        with warnings.catch_warnings():             # a few of DarkCast's files hold no points
            warnings.simplefilter("ignore", UserWarning)
            a = np.loadtxt(f, ndmin=2)
        if a.size == 0:
            continue
        up = a[:, cols.index("upper")] if "upper" in cols else None
        out.append((os.path.basename(f)[:-4], a[:, 0] * 1e9, a[:, cols.index("lower")], up))
    return out
