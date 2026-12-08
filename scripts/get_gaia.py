"""Download the Gaia DR4 products behind data/ from scratch and compare them with the saved copies.

STATUS: run end to end on 2026-12-08 (macOS, Python 3.14, astroquery 0.4.12). It selected
the same 12 comparison stars, re-downloaded the three target products with the SHA-256
sums listed in data/gaia_ccd_flags.txt, and rebuilt gaia_lc.txt and gaia_comp_ensemble.txt
to within the rounding of the saved files (times 0.0005 d, fluxes 0.01%). It was written
after the fact from the method recorded in the data file headers, not the original code.

Usage:  python3 scripts/get_gaia.py <out_dir> [<saved data dir, default: data>]
Needs:  pip install astroquery astropy numpy
No login needed (anonymous access).

Writes to <out_dir>:
  gaia_lc.txt, gaia_comp_ensemble.txt   same format as data/, then prints the largest differences
  raw/<RETRIEVAL_TYPE>_<source_id>.xml   the target's EPOCH_PHOTOMETRY, EPOCH_PHOTOMETRY_CCD and
                                        EPOCH_FLAGS_VARI VOTables as served (Gaia licence, CC BY-NC 3.0 IGO),
                                        with their SHA-256 printed for comparison with data/gaia_ccd_flags.txt
"""
import sys, os, io, time, hashlib, urllib.request, urllib.error
import numpy as np
from astropy.io.votable import parse_single_table
from astroquery.gaia import Gaia

TARGET = 6497287883844626688
RA, DEC = 358.01367, -54.98339
out = sys.argv[1]
saved = sys.argv[2] if len(sys.argv) > 2 else 'data'
os.makedirs(out + '/raw', exist_ok=True)

# Column names as they appear in the header of data/gaia_lc.txt.
COLS = ['g_obs_time', 'g_n_obs', 'g_flux', 'g_flux_err', 'bp_flux', 'bp_flux_err',
        'rp_flux', 'rp_flux_err', 'transit_acq_flags', 'transit_proc_flags']
# DR4 datamodel names, where they differ from the names used in data/gaia_lc.txt
DR4NAME = {'g_flux_err': 'g_flux_error', 'bp_flux_err': 'bp_flux_error', 'rp_flux_err': 'rp_flux_error'}
URL = ('https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE={rt}&ID={sid}'
       '&RELEASE=Gaia+DR4&DATA_STRUCTURE=DATAMODEL_STANDARD&FORMAT=votable')


def fetch(rt, sid, keep=False):
    """Return one DR4 DataLink product for one source as an astropy Table (takes ~30 s per call)."""
    for attempt in range(5):   # the data server sometimes resets the connection; retry with backoff
        try:
            with urllib.request.urlopen(URL.format(rt=rt, sid=sid), timeout=600) as r:
                raw = r.read()
            break
        except (ConnectionError, TimeoutError, urllib.error.URLError) as e:
            if attempt == 4:
                raise
            print(f'  {rt} {sid}: {e!r}, retrying in {30 * (attempt + 1)} s')
            time.sleep(30 * (attempt + 1))
    if keep:
        fn = f'{out}/raw/{rt}_{sid}.xml'
        open(fn, 'wb').write(raw)
        print(f'{fn}: {len(raw)} bytes, sha256 {hashlib.sha256(raw).hexdigest()}')
    return parse_single_table(io.BytesIO(raw)).to_table()


def epoch_photometry(sid, keep=False):
    t = fetch('EPOCH_PHOTOMETRY', sid, keep)
    for c in COLS:
        if c not in t.colnames and DR4NAME.get(c) in t.colnames:
            t.rename_column(DR4NAME[c], c)
    missing = [c for c in COLS if c not in t.colnames]
    if missing:
        raise SystemExit(f'columns {missing} not found; available: {t.colnames}')
    return t


# 1. comparison stars: DR4 G 17.5-19.3 within 4.3', NON_VARIABLE, RUWE < 1.4
q = f"""SELECT source_id, phot_g_mean_mag, ruwe, phot_variable_flag
FROM gaiadr4.gaia_source
WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE({RA}, {DEC}, {4.3/60}))
  AND phot_g_mean_mag BETWEEN 17.5 AND 19.3
  AND phot_variable_flag = 'NON_VARIABLE' AND ruwe < 1.4
  AND source_id != {TARGET}"""
comps = Gaia.launch_job(q).get_results()
print(f'{len(comps)} comparison stars selected (saved ensemble used 12)')

tgt = epoch_photometry(TARGET, keep=True)
for rt in ['EPOCH_PHOTOMETRY_CCD', 'EPOCH_FLAGS_VARI']:   # behind data/gaia_ccd_flags.txt
    fetch(rt, TARGET, keep=True)
lcs = {int(s): epoch_photometry(int(s)) for s in comps['source_id']}
tgt.sort('g_obs_time')
A = np.array([np.asarray(tgt[c], dtype=float) for c in COLS]).T
A = A[np.isfinite(A[:, 2])]
np.savetxt(out + '/gaia_lc.txt', A, fmt='%.4f', header=' '.join(COLS))

# 2. ensemble: each comparison normalised to its pre-2018.0 median, then the median
#    over stars at each target transit (matched within 0.01 d, i.e. the same FoV transit)
t = A[:, 0]
T2018 = 2458119.5 - 2455197.5      # 2018.0 in the same time system (TCB, JD-2455197.5), to ~0.0005 d
rel = []
for sid, lc in lcs.items():
    ct = np.asarray(lc['g_obs_time'], float); cf = np.asarray(lc['g_flux'], float)
    ok = np.isfinite(cf); ct, cf = ct[ok], cf[ok]
    cf = cf / np.median(cf[ct < T2018])
    row = np.full(len(t), np.nan)
    for i, ti in enumerate(t):
        j = np.argmin(np.abs(ct - ti))
        if abs(ct[j] - ti) < 0.01:
            row[i] = cf[j]
    rel.append(row)
ens = np.nanmedian(np.array(rel), axis=0)
np.savetxt(out + '/gaia_comp_ensemble.txt', np.c_[t, ens], fmt=['%.4f', '%.4f'],
           header=f'g_obs_time  median relative G flux of {len(rel)} comparison stars')

# 3. compare with the saved files
for name, col in [('gaia_lc.txt', 2), ('gaia_comp_ensemble.txt', 1)]:
    S = np.loadtxt(f'{saved}/{name}'); N = np.loadtxt(f'{out}/{name}')
    print(f'{name}: saved {len(S)} rows, new {len(N)} rows')
    if len(S) == len(N):
        print(f'  max |time diff| {np.abs(S[:,0]-N[:,0]).max():.4f} d, '
              f'max |relative diff| in column {col}: {np.nanmax(np.abs(S[:,col]/N[:,col]-1)):.4f}')
