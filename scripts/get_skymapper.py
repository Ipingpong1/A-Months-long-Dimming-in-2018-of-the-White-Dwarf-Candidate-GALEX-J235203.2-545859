"""Download the SkyMapper DR4 photometry in data/skymapper_lc.txt from scratch and recalibrate it.

STATUS: approximate. Run end to end on 2026-12-08 (macOS, Python 3.14, pyvo 1.10). It
matched all 55 saved rows, but the per-image offset below is a reconstruction of the
method recorded in the header of data/skymapper_lc.txt, not the original code: g, r and i
agree to within 0.008 mag (33 of 44 rows exactly), v to within 0.031 mag. The saved
data/skymapper_lc.txt, from which the numbers in the note were computed, is the reference.

Usage:  python3 scripts/get_skymapper.py <out_dir> [<saved data dir, default: data>]
Needs:  pip install pyvo astropy numpy
Uses the public, anonymous SkyMapper TAP service.

Method (from the data file header): each image is recalibrated by the median offset
of field stars within 4.2' (14.5 < g < 19.5, flags < 4, error < 0.1 mag). Here the
offset of a star in an image is its mag_psf minus that star's median mag_psf over
all its good detections in the same filter.
"""
import sys, os
import numpy as np
import pyvo

RA, DEC = 358.01367, -54.98339
out = sys.argv[1]
saved = sys.argv[2] if len(sys.argv) > 2 else 'data'
os.makedirs(out, exist_ok=True)
tap = pyvo.dal.TAPService('https://api.skymapper.nci.org.au/public/tap/')

# target object_id: nearest dr4.master object within 3"
m = tap.search(f"""SELECT object_id, raj2000, dej2000 FROM dr4.master
WHERE 1 = CONTAINS(POINT('ICRS', raj2000, dej2000), CIRCLE('ICRS', {RA}, {DEC}, {3/3600}))""").to_table()
if len(m) != 1:
    raise SystemExit(f'expected one master object within 3", found {len(m)}')
tid = int(m['object_id'][0])

# all detections of every master object within 4.2', with image metadata.
# Done in two steps: the single cone-plus-join query times out on the sync endpoint, and
# run_async fails because pyvo cannot parse the UWS destruction time this service returns.
from astropy.table import vstack, join
ms = tap.run_sync(f"""SELECT object_id, g_psf FROM dr4.master
WHERE 1 = CONTAINS(POINT('ICRS', raj2000, dej2000), CIRCLE('ICRS', {RA}, {DEC}, {4.2/60}))""", maxrec=100000).to_table()
ids = [int(x) for x in ms['object_id']]
parts = []
for i in range(0, len(ids), 50):
    parts.append(tap.run_sync(f"""SELECT p.object_id, p.image_id, p.filter, p.mag_psf, p.e_mag_psf, p.flags,
       i.date, i.image_type, i.fwhm_mean
FROM dr4.photometry AS p JOIN dr4.images AS i ON p.image_id = i.image_id
WHERE p.object_id IN ({','.join(map(str, ids[i:i+50]))})""", maxrec=1000000).to_table())
P = join(vstack(parts), ms, keys='object_id')
print(f'{len(P)} detections of {len(set(P["object_id"]))} objects')

oid = np.asarray(P['object_id']); img = np.asarray(P['image_id']); flt = np.asarray(P['filter']).astype(str)
mag = np.asarray(P['mag_psf'], float); err = np.asarray(P['e_mag_psf'], float); flg = np.asarray(P['flags'], int)
gm = np.asarray(P['g_psf'], float)
good = (oid != tid) & (gm > 14.5) & (gm < 19.5) & (flg < 4) & (err < 0.1) & np.isfinite(mag)

ref = {}
for o, f in set(zip(oid[good], flt[good])):
    s = good & (oid == o) & (flt == f)
    ref[(o, f)] = np.median(mag[s])
dev = np.array([mag[k] - ref[(oid[k], flt[k])] if good[k] else np.nan for k in range(len(P))])

rows = []
for k in np.where(oid == tid)[0]:
    s = good & (img == img[k])
    n = int(s.sum())
    off = np.median(dev[s]) if n else np.nan
    sc = np.std(dev[s], ddof=1) if n > 1 else np.nan
    corr = mag[k] - off if n else mag[k]
    itype = 'bad' if 'bad' in str(P['image_type'][k]).lower() else str(P['image_type'][k])
    rows.append((float(P['date'][k]), flt[k], corr, err[k], off, n, sc, flg[k], itype, float(P['fwhm_mean'][k])))
rows.sort()
with open(out + '/skymapper_lc.txt', 'w') as fh:
    fh.write('# mjd filter mag_corr e_mag ensemble_offset n_comp comp_scatter sextractor_flags image_type image_fwhm_mean_arcsec\n')
    for r in rows:
        fh.write('%.4f %s %.3f %.3f %.3f %d %.3f %d %s %.1f\n' % r)

# compare with the saved file (matched by time and filter)
S = [l.split() for l in open(saved + '/skymapper_lc.txt') if not l.startswith('#')]
d = []
for s in S:
    best = [r for r in rows if r[1] == s[1] and abs(r[0] - float(s[0])) < 0.0007]
    if best:
        d.append(best[0][2] - float(s[2]))
d = np.array(d)
print(f'saved {len(S)} rows, new {len(rows)} rows, matched {len(d)}; '
      f'mag_corr difference: median {np.median(d):+.3f}, max |diff| {np.abs(d).max():.3f}')
