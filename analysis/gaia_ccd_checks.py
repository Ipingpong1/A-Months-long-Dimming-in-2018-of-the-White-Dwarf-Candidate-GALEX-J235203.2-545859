"""Check the two Gaia statements in the note that rest on DPAC per-CCD products.

Usage: python3 analysis/gaia_ccd_checks.py data

1. Which transits DPAC's variability processing excluded from its G field-of-view
   light curve (g_rfov_ccd_used all False), shown as open circles in Figure 1.
2. Whether the AF CCD fluxes within each dimmed transit agree as well as at baseline
   ("the individual CCD fluxes within each dimmed Gaia transit agree as well as at baseline").

Reads data/gaia_ccd_flags.txt (see its header) and data/gaia_lc.txt.
"""
import sys
import numpy as np
from astropy.time import Time

d = sys.argv[1]
rows = [l.split() for l in open(d + '/gaia_ccd_flags.txt') if not l.startswith('#') and l.strip()]
t = np.array([float(r[1]) for r in rows])
ccd_used = [r[4] for r in rows]
rfov_used = [r[5] for r in rows]
flux = np.array([[float(x) for x in r[6].split(',')] for r in rows])
ferr = np.array([[float(x) for x in r[7].split(',')] for r in rows])

A = np.loadtxt(d + '/gaia_lc.txt')
assert len(A) == len(t) == 121, 'expected 121 transits'
order = np.argsort(t)
assert np.allclose(np.sort(t), A[:, 0], atol=1e-5), 'transit times do not match data/gaia_lc.txt'
t, flux, ferr = t[order], flux[order], ferr[order]
ccd_used = [ccd_used[i] for i in order]; rfov_used = [rfov_used[i] for i in order]
yr = Time(2455197.5 + A[:, 0], format='jd', scale='tcb').decimalyear
g = A[:, 2]; rel = g / np.median(g[yr < 2018.0])
utc = Time(2455197.5 + t, format='jd', scale='tcb').utc.iso

print('== 1. Transits excluded from the DPAC G FoV variability light curve (g_rfov_ccd_used all False)')
excl = np.array([s == 'F' * 10 for s in rfov_used])
for i in np.where(excl)[0]:
    print(f'  {t[i]:.4f}  {utc[i][:16]} UTC  rel. flux {rel[i]:.3f}')
print(f'  {excl.sum()} of {len(t)} excluded; all dimmed (rel < 0.95): {bool(np.all(rel[excl] < 0.95))}   '
      '[note: five event transits; figure: open circles]')

print('\n== 2. Agreement of AF CCD fluxes within each transit')
chi = np.full(len(t), np.nan); nccd = np.zeros(len(t), int)
for i in range(len(t)):
    use = np.array([c == 'T' for c in ccd_used[i][1:]]) & np.isfinite(flux[i]) & np.isfinite(ferr[i])  # [1:] drops SM
    f, e = flux[i, use], ferr[i, use]
    w = 1 / e ** 2; m = np.sum(w * f) / w.sum()
    chi[i] = np.sum(((f - m) / e) ** 2) / (use.sum() - 1); nccd[i] = use.sum()
base = rel > 0.95; dim = ~base
p = np.percentile(chi[base], [50, 90, 95])
print(f'  baseline transits (rel > 0.95, n={base.sum()}): reduced chi2 median {p[0]:.2f}, 90th pct {p[1]:.2f}, '
      f'95th pct {p[2]:.2f}, max {chi[base].max():.2f}')
print(f'  dimmed transits (rel < 0.95, n={dim.sum()}): reduced chi2 {chi[dim].min():.2f}-{chi[dim].max():.2f}, '
      f'{(chi[dim] > p[2]).sum()} above the baseline 95th percentile (chance expectation ~{0.05*dim.sum():.1f})')
for i in np.where(dim)[0]:
    print(f'    {utc[i][:16]}  rel {rel[i]:.3f}  {nccd[i]} AF CCDs  chi2r {chi[i]:.2f}')
print('  AF CCDs used per transit:', {int(k): int(v) for k, v in zip(*np.unique(nccd, return_counts=True))})
