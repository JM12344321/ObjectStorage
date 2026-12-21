# u24112c

Research note · 20 December 2026 · [MPC acknowledgment](Filing/MPC-receipt.md)

Run `python refit.py C` from the repository root. The reference calculation uses 10 positions and gives a radial RMS of 0.198954 arcseconds.

The original review uses six 2008 Subaru positions and four 2024 T09 positions. Its selected orbit has a period near 1,138 days. The December 17 work revises the 2008 reduction and tests an alternative near 947 days. Both versions are included. No additional date from the later image searches enters the ten-point fits.

## Compare like with like

Run `python compare_c.py` in the repository root. The two rows below hold the positions and weights fixed within each comparison. The local refit uses the same force model for both starting branches.

| Ten-point input | 1,138-day radial RMS | 947-day radial RMS | Weighted sum of squares, long / short |
|---|---:|---:|---:|
| Original | 0.198954″ | 0.200393″ | 7.024 / 7.210 |
| Revised | 0.116947″ | 0.119740″ | 5.758 / 5.810 |

The ten positions alone barely distinguish the branches. A decrease between the original and revised rows also reflects different centroids and weights. The earlier images provide the additional case for the 947-day branch.

## What the seven-tracklet test shows

Run `python check_c.py` from the root. Among 8,397 three-night paths, 956 groups share the first two nights. For 403 groups at least one path linked to some member of the seven-tracklet set. Two opposite 120″ shifts gave 403 and 425. A successful linkage alone is easy to obtain in this search. The file survey_by_path.csv retains one flag per path and field aggregated over all seven. It contains no other candidate's sky positions.

The more selective test uses six period families, 2,559 stored trials and 172 older exposures. For each trial the two dates in each block are summed and divided by the square root of two. Family 5 has just October 17 in its final block. Selection maximizes the weakest training block. The withheld block plays no role in choosing the winner or deciding which training scores are usable. check_c.py repeats that selection and counts the valid shifted comparisons from the archived tables.

| Block left out | Trial | Period (days) | Shifted scores at least as high |
|---|---:|---:|---:|
| None | 657 | 947.445 | 6 / 1,024 |
| 2002–03 | 657 | 947.445 | 11 / 1,013 |
| 2004 | 657 | 947.445 | 4 / 1,016 |
| 2007 | 831 | 947.418 | 15 / 1,003 |

The fixed 2007 check used trial 831. On October 17 the first and last halves scored 2.87 and 3.23. The odd frames alone were weaker at 1.17. October 16 scored just 0.07 for the full night. These splits reuse the same images. The fields are correlated, the dates had already been inspected, and the tests share input data. The control counts are neither independent probabilities nor a posterior for the identity.

The root refit reoptimizes the 947-day trial, yielding 947.519 days. Use the original fixed trials for the image test. The [December 17 tables](December-17) preserve the measured inputs, trials, exposure identifiers, projections and control scores. This replay begins at the saved scores and does not refilter the detector frames. C2 identifies the alternative fit to this same candidate. It has no separate filing.
