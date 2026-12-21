# Numerical method and provenance

## Offline fit

1. Read model.json. Each row stores UTC MJD, station, right ascension and declination in degrees, tangent-plane weights expressed as nominal one-sigma scales in arcseconds, a fit flag, TDB MJD and barycentric observer coordinates in AU. Unit weights are numerical choices. They do not assert a one-arcsecond measurement uncertainty.
2. Use the center indicated by body. Zero means the Sun. Codes 5, 6 and 7 refer to Jupiter, Saturn and Uranus system barycenters. Coordinates use ICRF axes. The state is position in AU and velocity in AU per day at the listed TDB epoch. The model's source field identifies the input record. Where a heliocentric seed needed conversion, the stored seed is already center-relative.
3. Interpolate the nine barycentric states by cubic Hermite interpolation. The table has the Sun, Mercury, Venus, Earth–Moon system, Mars, Jupiter, Saturn, Uranus and Neptune, in that order, every four days from MJD 52500 to 61296. Integrate the selected local state and a 6 × 6 transition matrix with SciPy DOP853, including direct and indirect gravity. The Jovian model adds the effective quadrupole of Jupiter and the four large inner satellites. Other centers use point masses.
4. Iterate one-way light time. Project observed minus predicted unit vectors onto east and north. The weighted least-squares update uses derivatives of the emission time and fitted state. Stop when the largest predicted normalized correction is below 0.0001. This is a seeded fit. A well-converged catalogue state can pass at the initial iteration.
5. Radial RMS equals the square root of the mean of squared east and north separations added per included observation. The unweighted number is shown even for weighted fits. The nominal two-body period is osculating. Perturbed fits, epochs, selected measurements and station conventions can differ from older summaries. The replay compares RMS with the reference to 0.0005 arcsecond.

## Reproduction environment

Tested in Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. Repeated floating-point results can differ slightly by platform. The model inputs carry exact doubles. Observation files intended for human inspection or formatted as MPC 80-column text can have lower printed precision.

The geometry was sampled from the research copy of JPL DE440s using jplephem. Original kernel SHA-256 is `c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2`. Observers combine Earth barycentric positions with ERFA c2t06a, Astropy UTC-to-TDB and UT1 times, zero polar motion and the station constants in sites.txt. The optional `python verify_geometry.py /path/to/de440s.bsp` requires the original kernel, astropy, pyerfa and jplephem. Local Earth-orientation tables can change observer vectors slightly. This optional check is independent of the offline refit.

## Evidence and scope

The numerical experiment starts at the measured positions. Each model includes the orbit seed, observer geometry and the actual weights used here. The corresponding reference file records the fitted state, period and east and north residuals in input order. Use the fit flag to distinguish measurements used for optimization (1) from comparisons withheld from it (0). The fit tests a proposed association. It cannot establish the reality of the detections, uniqueness of the linkage or discovery priority.

The original surveys and observing teams acquired the observations. The analysis uses pre-existing catalogue records and archival images from Subaru, Gemini, CFHT, CTIO and Rubin. See the candidate directories for station codes, dates, exposure identifiers where available and limitations specific to each reduction. Only the u24116a replay starts at calibrated cutouts. Its plate solutions, pointing paths and initial selections are inputs. The u24112c image comparison starts at stored measurements and trial scores. Rebuilding the original surveys, search and full-frame calibration is outside the scope of these tests.

Each filing note preserves the request ID, subject, UTC time and receipt text from the automated MPC acknowledgment. Personal contact information, subsequent correspondence and attachments are omitted. The two Jovian identification submissions also have their separate transaction records. Source hashes in those records refer to the original submissions. The repository's SHA256SUMS covers the published files except itself. It can detect changes to a copy. It cannot attest to a filing date.
