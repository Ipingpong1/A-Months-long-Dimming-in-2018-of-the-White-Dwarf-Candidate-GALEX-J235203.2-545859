# A months-long dimming in 2018 of the white dwarf candidate GALEX J235203.2-545859

Data, code and manuscript for a Research Note of the AAS (in preparation, not yet submitted) by Matias Ortiz Diez (New York University).

Target: Gaia DR4 6497287883844626688 = GALEX J235203.2-545859, RA 358.0137, Dec -54.9834, G = 18.5.

**Status: pre-submission version (manuscript v5).** Numbers may still change before publication.

Archived on Zenodo: [doi:10.5281/zenodo.24958492](https://doi.org/10.5281/zenodo.24958492).

## Contents

| path | what it is |
|---|---|
| `main.tex` | manuscript, v5 (AASTeX 7, class `aastex702`) |
| `figure1_v7.pdf` | Figure 1, as included by the manuscript |
| `aastex702.cls` | AASTeX v7.0.2 class file from the AAS, included so the manuscript compiles (LaTeX Project Public License) |
| `figure/make_figure_v7.py` | script that makes Figure 1 from `data/` |
| `figure/figure1_v7.png` | PNG version of Figure 1 |
| `data/gaia_lc.txt` | Gaia DR4 per-transit epoch photometry of the target (G, BP, RP fluxes and errors, acquisition and processing flags) |
| `data/gaia_ccd_flags.txt` | Gaia DR4 per-CCD AF fluxes and DPAC variability-processing CCD flags of the target, per transit. Backs the open circles in Figure 1 and the per-CCD statement in the text |
| `data/gaia_comp_ensemble.txt` | median relative G flux of 12 constant comparison stars within 4.3', at the target's transit times |
| `data/skymapper_lc.txt` | SkyMapper DR4 PSF photometry of the target, recalibrated per image against field stars, with flags, image type and seeing |
| `selection_queries/` | Gaia archive VOTables (with their ADQL) for the search that found the star, and a script that reproduces the 97-source inspection list. See its README |
| `skymapper_image_check/` | check of the 2018 May SkyMapper images at the target position. See its README |
| `analysis/check_numbers.py` | recomputes the numbers quoted in the text from `data/` and flags any that differ from the manuscript |
| `analysis/gaia_ccd_checks.py` | lists the transits DPAC's variability processing excluded, and tests whether the CCDs within each dimmed transit agree |
| `scripts/get_gaia.py`, `scripts/get_skymapper.py` | rebuild the files in `data/` from the public archives and compare them with the saved copies. The SkyMapper rebuild is approximate, see below |
| `LICENSE`, `LICENSE-data.md`, `CITATION.cff` | licences (MIT for code, CC BY 4.0 for original data and text, survey terms for survey data) and citation |

Column definitions are in the header of each data file. Gaia times (`g_obs_time`) are in days, TCB, minus 2455197.5, and Gaia fluxes are in electrons per second.

## What can be reproduced from this folder

Tested with Python 3.13 (Linux) and 3.14 (macOS), numpy 2.5, astropy 8.0 and matplotlib 3.11. Install with `pip install numpy astropy matplotlib`.

| step | command | expected result |
|---|---|---|
| Figure 1 | `python3 figure/make_figure_v7.py data figure1_v7.png` | writes `figure1_v7.png` and `figure1_v7.pdf`. With the [Inter](https://rsms.me/inter/) font installed, the PNG is pixel-identical to `figure/figure1_v7.png`; without it, matplotlib falls back to DejaVu Sans and only the text differs |
| numbers in the text | `python3 analysis/check_numbers.py data` | each quoted number next to the recomputed one; ends with `0 mismatch(es)` |
| DPAC-excluded transits and per-CCD agreement | `python3 analysis/gaia_ccd_checks.py data` | 5 of 121 transits excluded, all dimmed; the dimmed transits have reduced chi-squared 0.23-2.51 across their CCDs, with one above the baseline 95th percentile, as chance predicts |
| the 97 inspected candidates | `cd selection_queries && gunzip -k *.vot.gz && python3 reconstruct_97.py .` | `selected 97 \| in original 97: 97 \| original 97 missed: 0` |

Normalisation: Gaia fluxes are divided by the median of the 75 transits before 2018.0. SkyMapper magnitudes are referred to the median of each band before MJD 58200, after excluding points with flags >= 4 or errors >= 0.08 mag (shown faint in the figure).

## What cannot be reproduced from this folder

Two steps were done by hand or with code that was not kept. Their inputs and results are here, but no script repeats them.

1. **By-eye vetting of the 97 candidates.** The 97 light curves were inspected by eye, and this source was picked. There is no code or recorded criterion for that inspection. `reconstruct_97.py` rebuilds the list of 97 that was inspected, not the choice made from it. See `selection_queries/README.md`.
2. **SkyMapper aperture measurement of the 2018 May images.** The matched-aperture photometry of the target against its G = 13.4 neighbour was done once, and its code was not kept. The method, the images used and the results are in `skymapper_image_check/README.md`.

## Rebuilding the data from the archives

```
pip install astroquery pyvo
python3 scripts/get_gaia.py rebuilt
python3 scripts/get_skymapper.py rebuilt
```

Each script writes fresh copies of the `data/` files into `rebuilt/` and prints how far they differ from the saved copies. The original download code was not kept; both scripts were rewritten afterwards from the methods recorded in the data file headers. Both were run end to end on 2026 December 8 (macOS, Python 3.14, astroquery 0.4.12, pyvo 1.10):

- `get_gaia.py` selected the same 12 comparison stars and rebuilt `gaia_lc.txt` and `gaia_comp_ensemble.txt` to within the rounding of the saved files (times 0.0005 d, fluxes 0.01%). It also saves the target's raw Gaia DR4 VOTables (EPOCH_PHOTOMETRY, EPOCH_PHOTOMETRY_CCD, EPOCH_FLAGS_VARI) in `rebuilt/raw/`; their SHA-256 sums matched those in the header of `data/gaia_ccd_flags.txt`. With the full-precision archive values, the baseline chi-squared is 75.8 rather than the 76.0 computed from the rounded `data/gaia_lc.txt`.
- `get_skymapper.py` rebuilds the SkyMapper light curve only approximately, because its per-image calibration is a reconstruction of the original method. All 55 saved rows were matched; g, r and i agree to within 0.008 mag (33 of 44 rows exactly) and v to within 0.031 mag. The numbers in the note were computed from the saved `data/skymapper_lc.txt`, which remains the reference.

The archives' services change over time, so the scripts may need updating in future.

## Data credits

This work uses data from the European Space Agency mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC). Gaia data licence: https://www.cosmos.esa.int/web/gaia-users/license.

SkyMapper DR4: Onken et al. 2024, PASA 41, e061, doi:10.25914/5M47-S621. SkyMapper is owned and operated by The Australian National University's Research School of Astronomy and Astrophysics.

## Licence and citation

Code: MIT (`LICENSE`). The author's own data products and text: CC BY 4.0 (`LICENSE-data.md`). Values taken from Gaia and SkyMapper keep their providers' terms, which for Gaia is CC BY-NC 3.0 IGO. `aastex702.cls` belongs to the AAS and is under the LaTeX Project Public License. The manuscript is not licensed until publication. Please cite the Research Note once it is published (`CITATION.cff`).
