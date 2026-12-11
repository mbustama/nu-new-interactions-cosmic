# New interactions of high-energy cosmic neutrinos: From the Hubble scale to Earth

Data and code for the paper *New interactions of high-energy cosmic neutrinos: From the Hubble scale to Earth*, by
Mauricio Bustamante, Maria Petropavlova, Sudipta Das, and Sanjib Kumar Agarwalla. arXiv: [2612.17079](https://arxiv.org/abs/2612.17079).

<p align="center">
  <img src="figures/trip_illustration.png" width="760" alt="Four panels that zoom in on the trip of high-energy neutrinos: the Universe, the Milky Way, near the Sun, and inside the Earth, with callouts on what happens in each.">
</p>

*The trip of high-energy astrophysical neutrinos (Fig. 1 of the paper): the Universe, the Milky Way, near the Sun,
and inside the Earth.*

High-energy astrophysical neutrinos reach the Earth with TeV-PeV energies after trips of up to gigaparsecs, over which
the effects of new neutrino interactions can build up. A new mediator acts on them through the potential of ordinary
matter, through its decays and those of neutrinos, and through collisions with the relic neutrinos. The paper
transports the neutrinos through extragalactic space, the Milky Way, past the Sun, and through the Earth, with all
three processes together, for mediator masses from $10^{-30}$ eV to 1 GeV, in three classes of models: the
lepton-number symmetries $L_e - L_\mu$ and $L_e - L_\tau$, a dark portal, and secret neutrino interactions.

Comparing the predictions with the flavor composition and spectrum that IceCube measured yields limits up to 10 orders
of magnitude weaker than previous ones, which did not compute the full transport. Future telescopes could strengthen
them by factors of 2-70.

The image below links to a two-minute animated video of the paper, on YouTube.

<p align="center">
  <a href="https://youtu.be/WliMNDkHsjk"><img src="https://i.ytimg.com/vi/WliMNDkHsjk/maxresdefault.jpg" width="520" alt="Video on YouTube: New interactions of high-energy cosmic neutrinos: From the Hubble scale to Earth"></a>
</p>

This repository holds every limit of the paper, the $\chi^2$ grids they are read from, and the numbers and code that
redraw every figure of the paper.

## How to use it

* **The limits:** `data/limits.json`; see [The limits](#the-limits).
* **The $\chi^2$ grids:** `data/chi2/`, one file per model, mass range, data set, and source composition; see
  [The chi-squared grids](#the-chi-squared-grids).
* **The figures:** `figures/`, as PDF files, and `notebooks/figures.ipynb`, which redraws each one from `data/` and
  explains it. GitHub shows the notebook with its figures, without running it.

## The repository

```
README.md            this file
LICENSE              MIT for the code; CC BY 4.0 for data/ and figures/
requirements.txt     what the notebook needs
make_figures.py      runs the notebook in place: python make_figures.py
data/
  limits.json        every 95% C.L. limit of the paper, mass by mass
  chi2/              the chi^2 grid of each plane (see below)
  existing_bounds.json, cmb_lifetime.json, scalar_field_boundaries.json
                     the other lines of the limit figures
  <figure>.json      the numbers of each other figure (see Figures below)
figures/             every figure of the paper, as PDF; Fig. 1 also as PNG, for this page
notebooks/
  figures.ipynb      redraws every figure from data/
plotting/
  data.py            reads data/
  limits.py          reads the limits from the chi^2 grids, as the paper does
  existing_bounds.py reads the existing bounds
  style.py           the paper's figure style (matplotlibrc)
  <figure>.py        the paper's plotting code, one module per figure; the limit figures are drawn in the notebook
```

## The models and the data

| Model in the files | Mediator | Coupling | Masses |
|---|---|---|---|
| `le_lmu`, `le_ltau` | Gauge boson of $L_e - L_\mu$ or $L_e - L_\tau$ | $g'$ | $10^{-30}$ to $10^9$ eV |
| `dp_e`, `dp_mu`, `dp_tau` | Dark gauge boson, through a dark neutrino that mixes with $\nu_e$, $\nu_\mu$, or $\nu_\tau$ only | $g_D \vert U_{\alpha 4}\vert^2$ | $10^{-9}$ to $10^9$ eV |
| `si_<mediator>_<neutrinos>_<flavor>` | Secret interactions: `scalar` or `vector`, with `majorana` or `dirac` neutrinos, coupled to `e`, `mu`, `tau`, or all flavors (`universal`) | $g$ | $10^{-30}$ to $10^9$ eV |

Each model is computed on two grids: one of ultralight masses, up to $10^4$ eV ($10^3$ eV for secret interactions),
and one of MeV masses, from there up to $10^9$ eV. The figures join them.

The data sets, each fitted on its own:

* `icecube_mese_flavor_spectrum` (*Today: IceCube MESE flavor + spectrum*): IceCube's flavor composition, measured
  with its medium-energy starting events (MESE, 11.4 yr), and its energy spectrum, from the joint fit of its cascades
  and tracks.
* `projected_eight_telescopes` (*Projected: eight telescopes, 10 yr each*): simulated events, without a new
  interaction, in IceCube, IceCube-Gen2, KM3NeT/ARCA, Baikal-GVD, P-ONE, TRIDENT, NEON, and HUNT.

The flavor composition at the sources is either fixed to that of pion decay, $\nu_e : \nu_\mu : \nu_\tau = 1 : 2 : 0$
(`pion`), or fitted (`fitted`). The paper's limit figures show `fitted`; Fig. F.1 compares the two for $L_e - L_\mu$.

## The limits

`data/limits.json` holds the couplings disfavored at 95% C.L., nested as

```
limits_95cl[model][data set][composition]["masses"]
```

a list with one entry per mass computed, each holding:

* `log10_mass_eV`, the mass;
* `excluded_log10_coupling`, the disfavored couplings as intervals `[low, high]` in $\log_{10}$ of the coupling, or
  an empty list where none is disfavored (a mass can have more than one interval);
* `lowest_coupling_computed` and `highest_coupling_computed`; where `excluded_down_to_lowest_coupling` is true, the
  limit lies lower than the grid reaches;
* `plane`, the grid the mass comes from, and, for the ultralight grids, `thin_bands_not_shown`: thin excluded bands
  that the figures leave out (see `plotting/limits.py`).

Each model also lists its `not_modelled` lines, above which the paper makes no claim: $\log_{10} g$ = slope
$\times \log_{10}(M/{\rm eV})$ + intercept. The file's `how_to_read`, `models`, and `data_sets` fields explain every
key. A coupling is disfavored where $\Delta\chi^2 \geq 3.84$ at its mass, counted from the lowest $\chi^2$ at that
mass, with upper limits only; the notebook's section *How a limit is read* says how, in full.

With Python's standard library only:

```python
import json

limits = json.load(open("data/limits.json"))["limits_95cl"]
for m in limits["le_lmu"]["icecube_mese_flavor_spectrum"]["fitted"]["masses"]:
    print(m["log10_mass_eV"], m["excluded_log10_coupling"])
```

## The chi-squared grids

`data/chi2/<model>__<ultralight|mev>__<data set>__<composition>.json` holds one grid of fits: at each mass
(`log10_mass_eV`) and coupling (`log10_coupling`), `chi2[i][j]` is the lowest $\chi^2$ over every other parameter of
the fit; `chi2_no_new_interaction` is the fit without a new interaction. With them, a limit can be read at any
confidence level. The repository's reader does it as the paper does:

```python
from plotting import data, limits

plane = data.plane("dp_tau", "mev", "icecube_mese_flavor_spectrum", "fitted")
log10_mass, log10_coupling, field, _ = limits.field(plane)    # field > 0: disfavored at 95% C.L.
```

## Redrawing the figures

```
pip install -r requirements.txt
python make_figures.py
```

or open `notebooks/figures.ipynb` and run every cell. The notebook reads only `data/`; it needs none of the code that
computed the results.

Two things are needed to draw the figures exactly as in the paper. The figures set their text with LaTeX in Palatino,
so a LaTeX installation with the psnfss fonts; without it, matplotlib's own text is used. And the laboratory bounds on
$L_e - L_\mu$ and $L_e - L_\tau$ above 0.2 MeV (Figs. 12, F.1, and H.1) come from DarkCast, which is GPL-licensed and
not copied here: download it from gitlab.com/darkcast/releases and point the environment variable `DARKCAST` to its
folder,

```
DARKCAST=/path/to/darkcast python make_figures.py
```

Without it, those bounds are left out of the figures.

## Figures

| Figure in the paper | File | Data |
|---|---|---|
| 1: The trip of high-energy astrophysical neutrinos, an artist's rendition | `figures/trip_illustration.pdf` | `data/trip_illustration.json` |
| 2: How the mediator of each model couples to neutrinos | `figures/feynman_vertices.pdf` | none |
| 3: The processes of the trip | `figures/feynman_processes.pdf` | none |
| 4: Energy spectra of the neutrinos that each process returns | `figures/secondary_spectra.pdf` | `data/secondary_spectra.json` |
| 5: Mean free paths and decay lengths at $z = 0$ | `figures/mean_free_paths.pdf` | `data/mean_free_paths.json` |
| 6: The potential of $L_e - L_\mu$ along the trip, against the oscillation term | `figures/potential_along_trip.pdf` | `data/potential_along_trip.json` |
| 7: Where along the trip each family of mediators acts | `figures/species_along_trip.pdf` | `data/species_along_trip.json` |
| 8: The energy spectrum of each flavor at the end of each stage of the trip | `figures/spectra_at_stops.pdf` | `data/spectra_at_stops.json` |
| 9: What each ingredient of the calculation does to the flavor composition and the flux | `figures/three_classes.pdf` | `data/three_classes.json` |
| 10: IceCube's event rates with and without a new interaction | `figures/event_rates.pdf` | `data/event_rates.json` |
| 11: Which process sets the limits at each mediator mass, a sketch | `figures/limits_schematic.pdf` | none |
| 12: Limits on $L_e - L_\mu$ and $L_e - L_\tau$ | `figures/limits_le_lmu_le_ltau_fitted.pdf` | `data/chi2/le_*`, `data/existing_bounds.json`, `data/cmb_lifetime.json` |
| 13: Limits on the dark portal | `figures/limits_dark_portal_fitted.pdf` | `data/chi2/dp_*`, `data/existing_bounds.json`, `data/cmb_lifetime.json` |
| 14: Limits on secret interactions with a scalar mediator | `figures/limits_secret_interactions_scalar_fitted.pdf` | `data/chi2/si_scalar_*`, `data/existing_bounds.json`, `data/scalar_field_boundaries.json`, `data/cmb_lifetime.json` |
| 15: Limits on secret interactions with a vector mediator | `figures/limits_secret_interactions_vector_fitted.pdf` | `data/chi2/si_vector_*`, `data/existing_bounds.json`, `data/cmb_lifetime.json` |
| C.1: Secret interactions on Dirac and Majorana relic neutrinos, with and without their helicity | `figures/dirac_relic_helicity.pdf` | `data/dirac_relic_helicity.json` |
| E.1: Mean free path of $\nu_3$ on each relic neutrino, secret interactions | `figures/mean_free_paths_by_relic.pdf` | `data/mean_free_paths_by_relic.json` |
| F.1: Limits on $L_e - L_\mu$ with the source composition fitted or fixed to pion decay | `figures/limits_le_lmu_composition.pdf` | `data/chi2/le_lmu_*`, `data/existing_bounds.json`, `data/cmb_lifetime.json` |
| H.1: Existing bounds on $L_e - L_\alpha$, one by one | `figures/existing_bounds_lelalpha.pdf` | `data/existing_bounds.json`, `data/chi2/le_*`, `data/cmb_lifetime.json` |
| H.2: Existing bounds on secret interactions, one by one | `figures/existing_bounds_si.pdf` | `data/existing_bounds.json`, `data/chi2/si_*`, `data/cmb_lifetime.json` |
| I.1: How much present IceCube data prefer a new mediator | `figures/preference.pdf` | `data/preference.json` |
| J.1: Where the earlier estimate and our limits on $L_e - L_\mu$ part | `figures/provenance.pdf` | `data/provenance.json` |

`figures/` also holds Figs. 12-15 with pion-decay sources (`*_pion.pdf`), which the paper does not show.

## Data

Every file is JSON, with a `content` field that says what it holds. In the figures' files, an array is stored as
`{"dtype": ..., "values": [...]}`, with `null` for a value that is not a number; `plotting/data.py` reads them back.
The limits are rounded to six significant digits; the $\chi^2$ grids and the figures' numbers to ten.

## Sources

* IceCube's flavor composition: IceCube Collaboration, *Characterization of the three-flavor composition of cosmic
  neutrinos with IceCube*, Phys. Rev. Lett. **137**, 081002 (2026), arXiv:2510.24957; its data release, Harvard
  Dataverse, doi:10.7910/DVN/CBNMEB.
* IceCube's spectrum: IceCube Collaboration, *Improved measurements of the TeV-PeV extragalactic neutrino spectrum
  from joint analyses of IceCube tracks and cascades*, Phys. Rev. D **113**, 062002 (2026), arXiv:2507.22234.
* IceCube's through-going tracks (Fig. 10): *IceCube second track data release IceTracks-DR2*, Harvard Dataverse,
  version 3.1, doi:10.7910/DVN/MMIIZA.
* Neutrino mixing parameters: NuFIT 6.1, www.nu-fit.org; I. Esteban et al., JHEP **12** (2024) 216, arXiv:2410.05380.
* The earlier estimate in Figs. 9, 12, H.1, and J.1: S. K. Agarwalla et al., JHEP **08** (2023) 113, arXiv:2305.03675.
* The existing bounds: listed with their INSPIRE keys in `data/existing_bounds.json`, and in Table H.1 of the paper.
  DarkCast: P. Ilten et al., JHEP **06** (2018) 004, arXiv:1801.04847; C. Baruch et al., JHEP **11** (2022) 124,
  arXiv:2206.08563.
* Land outlines (Fig. 1): Natural Earth, 1:110m, public domain.

## How to cite

If you use these data or this code, please cite the paper:

M. Bustamante, M. Petropavlova, S. Das, and S. K. Agarwalla, *New interactions of high-energy cosmic neutrinos: From
the Hubble scale to Earth*, [arXiv:2612.17079](https://arxiv.org/abs/2612.17079) [hep-ph] (2026).

```bibtex
@article{Bustamante:2026sjl,
    author = "Bustamante, Mauricio and Petropavlova, Maria and Das, Sudipta and Agarwalla, Sanjib Kumar",
    title = "{New interactions of high-energy cosmic neutrinos: From the Hubble scale to Earth}",
    eprint = "2612.17079",
    archivePrefix = "arXiv",
    primaryClass = "hep-ph",
    reportNumber = "IOP/BBSR/2026-14",
    month = "12",
    year = "2026"
}
```

## License

The code is MIT-licensed; the data and the figures are CC BY 4.0. See `LICENSE`.
