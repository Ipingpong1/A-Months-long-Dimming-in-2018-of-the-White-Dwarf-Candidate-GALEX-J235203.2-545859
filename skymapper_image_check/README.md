# SkyMapper image check of the 2018 May minimum

Purpose: confirm that the faint SkyMapper catalogue points of 2018 May are the target itself, at its Gaia position, and not a blend with or artefact of the G = 13.4 neighbour 21" away.

Data: SkyMapper DR4 public SIAP service (api.skymapper.nci.org.au/public/siap/dr4), position 358.01367, -54.98339. 90" FITS cutouts of 25 images from 2017 May to 2018 May.

Method: the target centroid was measured within 2.5" of the Gaia position, using the simple TAN WCS in each cutout header. Matched-aperture photometry was done on the target and on the 21" neighbour, with the same radius R for both and a 7-11" sky annulus. The target/neighbour ratio was normalised to the median 2017 ratio in each band. The neighbour peaks at no more than 33,000 ADU above sky (saturation 65,440), so it is not saturated. FWHM is the header QAFWHM. Pixel scale 0.496".

| MJD | date | band | FWHM (") | centroid offset (") | rel. flux R = 3" | rel. flux R = 4.5" | catalogue (data/skymapper_lc.txt) |
|---|---|---|---|---|---|---|---|
| 58251.764 | 2018-05-13 | r | 3.3 | 0.84 | 0.52 | 0.55 | 0.547 |
| 58251.782 | 2018-05-13 | g | 3.5 | 0.67 | 0.56 | 0.58 | 0.550 |
| 58242.77-.78 | 2018-05-04 | r | 3.8-3.9 | 0.59 / 1.30 | 0.63 / 0.67 | 0.60 / 0.72 | 0.68-0.74 |
| 58242.79 | 2018-05-04 | g | 4.0-4.2 | 0.87 / 1.71 | 0.81 / 0.69 | 0.76 / 0.66 | |
| 58253.729 | 2018-05-15 | r | 4.4 | 0.97 | 0.56 | 0.57 | 0.56 |
| 58257.709 | 2018-05-19 | r | 4.4 | 0.95 | 0.53 | 0.52 | 0.60 |
| 58257.727 | 2018-05-19 | g | 4.8 | 0.41 | 0.56 | 0.56 | 0.58 |

2017 baseline: r, 7 images, rms 6.2% (R = 3") and 4.5% (R = 4.5"); g, 9 images, rms 9.6% and 12.8%. The g scatter is driven by the 2017-08-13 image (0.74 / 0.65), which is truncated at the image edge and has FWHM 4.9"; that is the flags-24 point excluded in the note. One 2017 image was dropped because the neighbour falls off the cutout. 2017 centroid offsets are 0.12-1.26" (median about 0.6"), and 2018 May offsets 0.41-1.71", with no systematic shift.

Result: in both 2018 May 13 images the target sits at its Gaia position, is cleanly separated from the 21" neighbour, and has no other source within 5". This independent measurement gives 0.52-0.58 of the 2017 flux, in agreement with the catalogue.

`may13_vs_2017_cutouts.jpg` compares seeing-matched images: 2017-07-26 r and g (FWHM 3.3" and 3.4") against 2018-05-13 r and g (FWHM 3.3" and 3.5"). Cutouts are shown as stored, not rotated to north up.

Caveats:
- A single reference star (the neighbour) is used, and its own constancy is not tested here. The catalogue recalibration, which uses 5-16 stars, agrees.
- Target S/N in the May images is about 5-12 per peak pixel, so single-image errors are about 5-10%.
- Gaia proper motion was not applied; the offsets are well under 1" either way.
- The measurement code is not included in this folder.
