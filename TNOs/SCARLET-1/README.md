# SCARLET-1 · RL00jqx

Research note · 20 December 2026 · [MPC acknowledgment](Filing/MPC-receipt.md)

Run `python refit.py S1` from the repository root. The reference fit uses 16 positions and yields a radial RMS of 0.104615″.

The proposed association combines ten existing 2025 Rubin X05 observations of RL00jqx with six provisional DECam W84 positions. The DECam pairs are from April 30 and May 4, 2014 and June 6, 2021. See the [six measurements](Review/W84_six_motion_supported_REVIEW_ONLY.csv) and [detector provenance](Review/primary_native_science_provenance.csv).

The 2014 quality flags and missing weight or mask products need further review. Motion and a small radial RMS cannot resolve those concerns. The historical file named 2014_motion_only contains all 16 positions, including the 2021 pair. No exploratory extensions enter this fit.
