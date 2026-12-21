# Candidate outer satellites and trans-Neptunian objects

**James Mifflin · Research record · 20 December 2026**

This study tests whether observations separated by years can be linked by a single orbit. It covers three proposed satellites of Jupiter, three proposed satellites of Uranus and two trans-Neptunian object (TNO) candidates. The labels identify working hypotheses. All eight remain candidates in this report.

## Proposed linkages

| System | Candidate | Observational basis | Positions fitted | Radial RMS (″) | MPC review request |
|---|---|---|---:|---:|---|
| Jupiter | [W · j17W29a](Jovian%20Moons/W%20-%20j17W29a/README.md) | Catalogue, 2017–2026 | 26 | 0.307 | [TNONSHLP-279](Jovian%20Moons/W%20-%20j17W29a/Filing/MPC-receipt.md) |
| Jupiter | [K · as09c2b](Jovian%20Moons/K%20-%20as09c2b/README.md) | Catalogue, 2011–2025 | 17 | 0.337 | [TNONSHLP-283](Jovian%20Moons/K%20-%20as09c2b/Filing/MPC-receipt.md) |
| Jupiter | [J · j17E09a](Jovian%20Moons/J%20-%20j17E09a/README.md) | Catalogue, 2017–2026 | 23 | 0.397 | [TNONSHLP-290](Jovian%20Moons/J%20-%20j17E09a/Filing/MPC-receipt.md) |
| Uranus | [u24116a](Uranian%20Moons/u24116a/README.md) | Subaru, 2008 and 2024 | 10 | 0.094 | [TNONSHLP-297](Uranian%20Moons/u24116a/Filing/MPC-receipt.md) |
| Uranus | [u24112b](Uranian%20Moons/u24112b/README.md) | Subaru, 2008 and 2024 | 10 | 0.128 | [TNONSHLP-300](Uranian%20Moons/u24112b/Filing/MPC-receipt.md) |
| Uranus | [u24112c](Uranian%20Moons/u24112c/README.md) | Subaru, 2008 and 2024, original reduction | 10 | 0.199 | [TNONSHLP-298](Uranian%20Moons/u24112c/Filing/MPC-receipt.md) |
| TNO | [LEVIATHAN-1 · RL00js0](TNOs/LEVIATHAN-1/README.md) | Rubin and DECam, 2019–2026 | 16 | 0.159 | [TNONSHLP-285](TNOs/LEVIATHAN-1/Filing/MPC-receipt.md) |
| TNO | [SCARLET-1 · RL00jqx](TNOs/SCARLET-1/README.md) | Rubin and DECam, 2014–2025 | 16 | 0.105 | [TNONSHLP-288](TNOs/SCARLET-1/Filing/MPC-receipt.md) |

The residuals measure agreement with the observations used in each local fit. A small residual alone cannot establish that the detections belong to one object. The Minor Planet Center (MPC) ticket numbers document requests for review. They do not establish acceptance, formal designations or discovery credit.

## Tests outside the fitted data

For u24116a, the ten fitted observations predict the two January 2025 Gemini measurements to within 0.26″ and 0.16″. For u24112b, the corresponding separations for the two provisional 2004 CFHT measurements are 0.16″ and 0.36″.

For u24112c, two orbits with periods near 1,138 and 947 days fit the revised ten measurements almost equally well. In a separate retrospective test of 172 earlier exposures, the 947-day family was selected each time one of three observing periods was withheld. Six of 1,024 shifted searches matched or exceeded the full score. These controls reuse images and do not give a probability that the linkage is correct.

## Independent work on RL00js0

LEVIATHAN-1 overlaps [the RL00js0 report on Skydex](https://github.com/macrogrants/skydex/blob/main/findings/rl00js0.md). Both use the same three 2019 DECam exposures. The [case note](TNOs/LEVIATHAN-1/README.md) separates the December 7 MPC acknowledgment, the other analyses and this public release.

## Reproduce the fits

Use a clean checkout and Python 3.10 or later. The first command checks the files, the stored residuals and the model set using only the standard library. After installing the dependencies, all calculations below run offline.

~~~sh
python check.py
python -m pip install -r requirements.txt
python refit.py
python compare_c.py
python check_c.py
~~~

The [inventory](inventory.csv) lists the model keys. For example, `python refit.py L1 S1` runs only the two TNO fits. There are nine fits for eight candidates because C2 tests a different orbital period for u24112c. See the [numerical method](METHODS.md) for units, force model and limitations. The [u24116a instructions](Uranian%20Moons/u24116a/README.md) also reproduce the Subaru measurements and a targeted Gemini test from calibrated cutouts.

## Attribution

James Mifflin carried out this AI-assisted linkage and archival analysis using existing observations and survey images. Credit for the original observations remains with the respective observers and survey teams. Please cite this repository and the specific commit when using these results.
