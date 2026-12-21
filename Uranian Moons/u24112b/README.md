# u24112b

Research note · 20 December 2026 · [MPC acknowledgment](Filing/MPC-receipt.md)

Run `python refit.py B` from the repository root. The reference fit uses 10 positions and yields a radial RMS of 0.128214″.

Six 2008 and four 2024 Subaru measurements determine the orbit here. The two provisional September 2004 CFHT positions were withheld from the optimization. They lie 0.160″ and 0.360″ from the predictions. Withholding them from the fit does not make this test blind.

The [earlier Find_Orb residuals](Review/Find_Orb/core_residuals.csv) use DE421 and station T14 for CFHT. Some cross-season calculations used the historical station code 568. The [separate cross-season check](Review/cross-season.csv) passed its joint test when trained on October 2007, but failed when trained on September 2004. The asymmetry matters when assessing the two provisional measurements.
