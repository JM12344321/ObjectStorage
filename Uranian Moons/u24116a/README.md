# u24116a

Research note · 20 December 2026 · [MPC acknowledgment](Filing/MPC-receipt.md)

Run `python refit.py A` from the repository root. The reference calculation uses 10 positions and gives a radial RMS of 0.094490 arcseconds.

The ten-point fit uses six Subaru stack positions from 2008 and four T09 positions from 2024. Both Gemini nights remain outside the objective. The comparison file records predicted separations of about 0.258″ and 0.154″.

## Calibrated pixel replay

In the Replay directory, run the following commands with fresh output names.

~~~sh
python remeasure.py centroids-new.csv
python refit.py --positions centroids-new.csv --output fit-new.json
python gemini.py
~~~

The preserved routines operate on 191 calibrated Subaru cutouts and 38 Gemini exposures with the stored astrometric calibration and starting paths. See verified-run for the independently rerun output. The six Subaru centroids reproduce the archived positions. The local pixel replay gives 0.09446″ radial RMS. Its tabulation, tolerances and seed differ slightly from the root refit. The January fixed-path test has score 6.38. One of 40 archived displaced paths scored at least as high.
