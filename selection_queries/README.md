# Gaia DR4 selection queries

The search that found GALEX J235203.2-545859 was run on the Gaia DR4 archive (gaiadr4 tables) on 2026 December 4. Each `.vot.gz` file is the VOTable returned by the archive. The ADQL query is stored in each file's `QUERY` INFO element, and the archive job id is in the file name and in its `JOBID` element.

| file | query | result |
|---|---|---|
| `768113b5-8c180a0f-...vot.gz` | COUNT of gaia_source with Dec < -30, parallax_over_error > 3, G < 20, BP-RP < 1.5, M_G > 4(BP-RP) + 9.5 | 200,455 |
| `51ed7a76-8cab7082-...vot.gz` | the same, joined to vari_summary | 114,090 |
| `536b9056-8ba3c461-...vot.gz` | the same join, plus skewness_mag_g_fov > 1, outlier_median_g_fov > 10, max_mag_g_fov - median_mag_g_fov > 0.1 | 5,606 rows (includes the target) |
| `c75fce83-63a53adf-...vot.gz` | Gaia neighbours within 8" of the 97 sources inspected (their source_ids are listed in the query) | 2,443 pairs |
| `event_rate_count_G19.5.vot.gz` | as the first query, with G < 19.5 (used for an event-rate estimate in earlier drafts; the v5 manuscript does not quote it) | 67,460 |

The M_G cut is written in the queries as `parallax > 100*10^((4(BP-RP) + 9.5 - G)/5)`. This is a cut in colour and absolute magnitude, not a white dwarf catalogue.

Note that `outlier_median_g_fov` is the largest absolute deviation from the median, of either sign.

## From 5,606 to 97

The 97 sources whose light curves were inspected were chosen from the 5,606 by four cuts:

- |b| > 15 deg
- parallax_over_error > 5
- away from the Magellanic Clouds
- on the white dwarf sequence

The code for this step was not saved at the time, so the exact Magellanic Cloud radii and white-dwarf-sequence cut are not on record. `reconstruct_97.py` applies the rule below to the 5,606-row table and recovers exactly the same 97 source_ids (97 selected, none missed, none extra):

- |b| > 15 deg
- parallax_over_error > 5
- more than 10 deg from the LMC (80.89, -69.76) and more than 5 deg from the SMC (13.19, -72.83)
- M_G > 2.9(BP-RP) + 10.5

This rule was fitted after the fact. Any LMC radius from 8 to 11 deg and SMC radius from 5 to 9 deg give the same 97. The sequence cut only works for a slope of 2.88 to 2.91 and an intercept of 10.49 to 10.50, a window set by one blue star (BP-RP = -0.53, M_G = 8.96).

Usage:

```
gunzip -k *.vot.gz
python3 reconstruct_97.py .
```

## Setting the variability thresholds

The thresholds (skewness > 1, outlier > 10 sigma, amplitude > 0.1 mag) were chosen so that four known debris-transit white dwarfs with events inside the DR4 window pass them, and a non-variable white dwarf (WD J2100+2122) does not. The four are all north of Dec -30, so they are not part of this search. Their DR4 vari_summary values:

| Object | skewness_mag_g_fov | outlier_median_g_fov | Deepest dip |
|---|---|---|---|
| WD 1145+017 | 3.07 | 43 | 31% |
| ZTF J0139+5245 | 2.11 | 39 | 34% |
| ZTF J0328-1219 | 1.87 | 41 | 26% |
| ZTF J0313+5206 | 1.56 | 21 | 29% |
| WD J2100+2122 (control) | 0.39 | 3.5 | none |

Because the thresholds were tuned on these objects, the completeness and false-positive rate of the search are not known.

## After the 97

The DR4 epoch light curves of the 97 were downloaded. 26 had at least two transits more than 8% and more than 5 sigma faint. Inspecting those 26 by eye left this star as the clearest coherent event. Many of the 26 had faint points bunched in the same time windows (2014.6-2014.7, 2015.3-2015.4 and 2016.5-2016.6), which points to calibration effects rather than the stars. The code for this step was not saved, and repeating it requires downloading the 97 light curves again.
