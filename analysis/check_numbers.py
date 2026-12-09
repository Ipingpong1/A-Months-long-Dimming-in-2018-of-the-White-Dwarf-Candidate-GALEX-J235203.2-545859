"""Recompute the numbers quoted in the note (main.tex) from the files in data/.

Usage: python3 analysis/check_numbers.py data

Each check prints the value computed here, the value as written in main.tex in
[brackets], and OK or MISMATCH (the computed value rounded to the precision written
in the text). A final section prints related numbers that v5 no longer quotes.
Not checked here: the 97 screened candidates (selection_queries/reconstruct_97.py),
the DPAC-excluded transits and per-CCD agreement (analysis/gaia_ccd_checks.py), the
SkyMapper aperture photometry of the May 13 images (skymapper_image_check/README.md),
and catalogue values (G, BP-RP, parallax, WD probability, XP classifications).
"""
import sys
import numpy as np
from astropy.time import Time

d = sys.argv[1]
bad = []


def rnd(x, nd):
    """Round half away from zero (Python's round() rounds half to even)."""
    return float(np.sign(x) * np.floor(abs(x) * 10 ** nd + 0.5) / 10 ** nd)


def check(label, value, quoted, nd):
    """Compare value, rounded to nd decimals, with the number quoted in the text."""
    ok = rnd(float(value), nd) == rnd(float(quoted), nd)
    if not ok:
        bad.append(label)
    print(f'{"OK      " if ok else "MISMATCH"} {label}: {value:.{nd + 2}f}   [{quoted:.{nd}f}]')


def check_range(label, vals, lo, hi, nd):
    ok = rnd(vals.min(), nd) == lo and rnd(vals.max(), nd) == hi
    if not ok:
        bad.append(label)
    print(f'{"OK      " if ok else "MISMATCH"} {label}: {vals.min():.{nd+2}f}-{vals.max():.{nd+2}f}   [{lo:.{nd}f}-{hi:.{nd}f}]')


# ---------------------------------------------------------------- catalogue arithmetic
print('== Context (arithmetic on the quoted catalogue values)')
G, plx = 18.516, 5.713
check('distance 1/parallax, pc', 1000 / plx, 175, 0)
check('M_G', G + 5 * np.log10(plx / 1000) + 5, 12.30, 2)

# ---------------------------------------------------------------- Gaia DR4 G
A = np.loadtxt(d + '/gaia_lc.txt')
t, g, ge = A[:, 0], A[:, 2], A[:, 3]
tt = Time(2455197.5 + t, format='jd', scale='tcb')
yr, utc = tt.decimalyear, tt.utc
day = np.array([s[:10] for s in utc.iso])
base = yr < 2018.0
gm = np.median(g[base])
f, fe = g / gm, ge / gm
E = np.loadtxt(d + '/gaia_comp_ensemble.txt')
assert np.allclose(E[:, 0], t), 'comparison file is not on the same transit times'
c = E[:, 1]
on = lambda date: day == date

print('\n== Data and measurements: Gaia')
check('Gaia transits', len(t), 121, 0)
check('transits before 2018.0', base.sum(), 75, 0)
check('baseline robust scatter (1.4826*MAD), %', 100 * 1.4826 * np.median(np.abs(f[base] - 1)), 1.0, 1)
w = 1 / fe[base] ** 2
mu = np.sum(w * f[base]) / w.sum()
check('baseline chi2, weighted constant-flux fit', np.sum(((f[base] - mu) / fe[base]) ** 2), 76.0, 1)
check('  degrees of freedom', base.sum() - 1, 74, 0)
check('comparison stars in the ensemble (file header)',
      int(open(d + '/gaia_comp_ensemble.txt').readline().split('of ')[1].split()[0]), 12, 0)
check('rms of comparison-ensemble median, %', 100 * c.std(ddof=1), 0.5, 1)

print('\n== The dimming event: Gaia')
i_jan = np.where(on('2018-01-09'))[0][0]
check('2018 Jan 9', f[i_jan], 0.975, 3); check('  error', fe[i_jan], 0.011, 3)
i_apr = np.where(on('2018-04-14'))[0][0]
check('2018 Apr 14', f[i_apr], 1.07, 2); check('  error', fe[i_apr], 0.06, 2)
i = np.where(on('2018-05-06'))[0][0]
check('2018 May 6', f[i], 0.662, 3); check('  error', fe[i], 0.012, 3)
check('2018 Jun 9', f[on('2018-06-09')][0], 0.86, 2)
check_range('2018 Jul 22', f[on('2018-07-22')], 0.83, 0.92, 2)
check_range('2018 Aug 9', f[on('2018-08-09')], 0.90, 0.92, 2)
check_range('2018 Nov 29', f[on('2018-11-29')], 0.98, 0.99, 2)
ij = np.where(on('2018-07-22'))[0]
k1, k2 = ij[np.argmax(f[ij])], ij[np.argmin(f[ij])]
check('Jul 22 decrease, fraction of baseline', f[k1] - f[k2], 0.087, 3)
check('  over hours', (utc.mjd[k2] - utc.mjd[k1]) * 24, 4.22, 2)
check('2019 Apr 25 (deepest of the day)', f[on('2019-04-25')].min(), 0.78, 2)
im = np.where(on('2019-05-20'))[0]
check('2019 May 20 first', f[im[0]], 0.845, 3); check('  error', fe[im[0]], 0.010, 3)
check('2019 May 20 second', f[im[1]], 0.951, 3); check('  error', fe[im[1]], 0.005, 3)
check('  minutes between them', (utc.mjd[im[1]] - utc.mjd[im[0]]) * 1440, 107, 0)

# ---------------------------------------------------------------- SkyMapper
S = [l.split() for l in open(d + '/skymapper_lc.txt') if not l.startswith('#')]
mjd = np.array([float(s[0]) for s in S]); band = np.array([s[1] for s in S])
m = np.array([float(s[2]) for s in S]); e = np.array([float(s[3]) for s in S])
flg = np.array([int(s[7]) for s in S]); itype = np.array([s[8] for s in S]); fw = np.array([float(s[9]) for s in S])
gri = np.isin(band, list('gri'))
excl = (flg >= 4) | (e >= 0.08)
pre = mjd < 58200
may = (mjd > 58240) & (mjd < 58260)
y17 = (mjd > 57754) & (mjd < 58119)

print('\n== Data and measurements: SkyMapper')
print(f'         g, r, i points {gri.sum()}, failing the cuts {(gri & excl).sum()}; '
      f'2018 May flags {sorted(set(flg[may].tolist()))} [zero], image types {sorted(set(itype[may].tolist()))} [bad-seeing]')
med, zp, floor = {}, {}, {}
for b, fq, zq in [('g', 0.025, 0.010), ('r', 0.026, 0.012)]:
    s = (band == b) & pre & ~excl
    med[b] = np.median(m[s]); sd = m[s].std(ddof=1)
    floor[b] = np.sqrt(max(sd ** 2 - np.median(e[s]) ** 2, 0))  # scatter beyond the quoted errors
    zp[b] = 1.2533 * sd / np.sqrt(s.sum())                      # error of the baseline median
    check(f'{b} empirical scatter term, mag', floor[b], fq, 3)
    check(f'{b} baseline-median uncertainty, mag', zp[b], zq, 3)
check_range('seeing, 2018 May images, arcsec', fw[may], 3.2, 4.7, 1)
check_range('seeing, 2017 g/r/i images used, arcsec', fw[gri & y17 & ~excl], 2.5, 4.9, 1)


def rel(i, b):
    fl = 10 ** (-0.4 * (m[i] - med[b]))
    return fl, 0.921 * fl * np.sqrt(e[i] ** 2 + floor[b] ** 2 + zp[b] ** 2)


print('\n== The dimming event: SkyMapper (errors: formal + scatter term + baseline median)')
may4 = may & (mjd < 58243) & gri & ~excl
vals = np.array([rel(i, band[i])[0] for i in np.where(may4 & np.isin(band, ['g', 'r']))[0]])
check_range('2018 May 4, g and r', vals, 0.68, 0.74, 2)
for b, q, qe in [('g', 0.550, 0.018), ('r', 0.547, 0.024)]:
    i = np.where(may & (band == b) & (mjd > 58251) & (mjd < 58252))[0][0]
    fl, er = rel(i, b)
    check(f'2018 May 13 {b}', fl, q, 3); check('  error', er, qe, 3)
check('May 13 deficit, % below baseline (mean of g and r)', 100 * (1 - np.mean([rel(i, band[i])[0]
      for i in np.where(may & (mjd > 58251) & (mjd < 58252) & np.isin(band, ['g', 'r']))[0]])), 45, 0)

print('\n== Colour change, 2018 May (each r with the g measurements up to 40 min after it)')
ep, seps = {}, []
for i in np.where(may & (band == 'r') & ~excl)[0]:
    gi = np.where(may & (band == 'g') & ~excl & (mjd > mjd[i]) & (mjd - mjd[i] < 40 / 1440))[0]
    if len(gi) == 0:
        continue
    seps += list((mjd[gi] - mjd[i]) * 1440)
    eg = np.sqrt(e[gi] ** 2 + floor['g'] ** 2); w = 1 / eg ** 2
    Ag = np.sum((m[gi] - med['g']) * w) / w.sum(); sAg = 1 / np.sqrt(w.sum())
    Ar = m[i] - med['r']; sAr = np.hypot(e[i], floor['r'])
    ep[Time(mjd[i], format='mjd').iso[:10]] = (Ag - Ar, np.hypot(sAg, sAr), Ar)
check('nights with g-r pairs', len(ep), 3, 0)
check_range('g-r separations, minutes', np.array(seps), 8, 26, 0)
dc = np.array([v[0] for v in ep.values()]); sdc = np.array([v[1] for v in ep.values()])
w = 1 / sdc ** 2
mean, smean = np.sum(w * dc) / w.sum(), 1 / np.sqrt(w.sum())
check('mean Delta(g-r), mag', mean, -0.01, 2)
check('  error incl. baseline medians', np.sqrt(smean ** 2 + zp['g'] ** 2 + zp['r'] ** 2), 0.04, 2)

# ---------------------------------------------------------------- no longer in v5
print('\n== Not quoted in v5 (kept for reference)')
for k, (x, sx, Ar) in ep.items():
    print(f'  {k}: Delta(g-r) = {x:+.3f} +- {sx:.3f}; R_V=3.1 dust would give {0.305 * Ar:+.3f}')
pred = np.array([0.305 * v[2] for v in ep.values()])
C = np.diag(sdc ** 2) + zp['g'] ** 2 + zp['r'] ** 2   # shared baseline medians correlate the nights
Ci = np.linalg.inv(C)
dchi = (dc - pred) @ Ci @ (dc - pred) - dc @ Ci @ dc
print(f'  dust vs grey: Delta chi2 = {dchi:.1f} (~{np.sqrt(max(dchi, 0)):.1f} sigma)')
dpac = np.isin(np.round(t, 4), [3124.5701, 3124.8203, 3124.8943, 3142.5788, 3426.8930])
jo = (utc.mjd >= 58635) & (utc.mjd < 58787) & ~dpac   # 2019 Jun 1 - Oct 31
print(f'  2019 Jun-Oct ({jo.sum()} transits): target mean {f[jo].mean():.3f} +- {f[jo].std(ddof=1)/np.sqrt(jo.sum()):.3f}, '
      f'comparison mean {c[jo].mean():.3f} +- {c[jo].std(ddof=1)/np.sqrt(jo.sum()):.3f}')
dim = ~base & (f < 0.95)
print(f'  {dim.sum()} post-2018.0 transits below 0.95; largest comparison deviation at them {100*np.abs(c[dim]-1).max():.2f}%')
print(f'  event-rate estimate 8e-5 /WD/yr x 67460 WDs x 5.5 yr = {8e-5*67460*5.5:.0f}')

print(f'\n{len(bad)} mismatch(es)' + (': ' + '; '.join(bad) if bad else ''))
