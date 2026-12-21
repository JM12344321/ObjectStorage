# LEVIATHAN-1 · RL00js0

Research note · 20 December 2026 · [MPC acknowledgment](Filing/MPC-receipt.md)

Run `python refit.py L1` from the repository root. The reference fit uses 16 positions and yields a radial RMS of 0.159473″.

The 16 positions consist of eleven pre-existing 2025 Rubin observations of RL00js0, two 2026 Rubin broker positions and three provisional 2019 DECam measurements. The [exposure ledger](Review/source_exposures.csv) identifies the 2019 detectors and their hashes. The [position table](Review/review_astrometry.csv) gives the measurements.

## Overlap with other work

The MPC helpdesk acknowledged this proposed linkage on **7 December 2026 at 16:42:27 UTC**. This repository makes the analysis public on 20 December. Those dates refer to different events.

[Anton Wilhelm Doos’s Skydex report](https://github.com/macrogrants/skydex/blob/main/findings/rl00js0.md) lists December 13 and credits earlier posts by GlimmerTrace. Its 23-position solution includes the same three W84 exposures on May 14 and June 8, 2019, plus CFHT measurements from 2016 and 2023 absent from this fit. See also the [December 16 independent remeasurement](https://github.com/macrogrants/skydex/blob/main/findings/followups/rl00js0/independent-remeasurement-and-orbit.md). These reductions share underlying observations and should not be counted as additional detections. This record makes no claim of first discovery.
