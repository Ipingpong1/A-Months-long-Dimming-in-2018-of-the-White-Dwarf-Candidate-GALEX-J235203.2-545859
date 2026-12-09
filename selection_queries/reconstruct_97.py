# Post-hoc reconstruction (2026-12-06) of the 5,606 -> 97 step of the Dec 4 screen.
# The original cut code was not saved. This rule reproduces the exact 97-source list
# (taken from the IN (...) list of the c75fce83 neighbour query) from the 5,606 VOTable.
# Usage: python3 -I reconstruct_97.py <dir with 536b9056*.vot and c75fce83*.vot (gunzipped)>
import re, glob, sys, numpy as np
from astropy.io.votable import parse_single_table
from astropy.coordinates import SkyCoord
d = sys.argv[1]
q = open(glob.glob(d + '/c75*.vot')[0]).read()
ids = set(int(x) for x in re.search(r'IN \(([^)]*)\)', q).group(1).split(','))
t = parse_single_table(glob.glob(d + '/536*.vot')[0]).to_table()
MG = np.array(t['phot_g_mean_mag'] + 5*np.log10(t['parallax']/100)); bp = np.array(t['bprp'])
c = SkyCoord(t['ra'], t['dec'], unit='deg')
dLMC = c.separation(SkyCoord(80.89, -69.76, unit='deg')).deg
dSMC = c.separation(SkyCoord(13.19, -72.83, unit='deg')).deg
keep = ((np.abs(np.array(t['b'])) > 15) & (np.array(t['parallax_over_error']) > 5)
        & (dLMC > 10) & (dSMC > 5) & (MG > 2.9*bp + 10.5))
sel = set(np.array(t['SOURCE_ID'])[keep].tolist())
print('selected', len(sel), '| in original 97:', len(sel & ids), '| original 97 missed:', len(ids - sel))
