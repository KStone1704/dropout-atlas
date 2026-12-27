# Legacy V3 archive notes

These notes describe the optional V3 archive and its historical measurements. For the standalone synthetic sky, see the [demo walkthrough](walkthrough.md).

## Three views, two kinds of evidence

| View | Input in archive mode | Interpretation |
| --- | --- | --- |
| Sky viewer | Observed EDFS-a mosaic or original crop | Inspect an object, fluxes, fit and repeat-visit evidence. Counts reflect candidate rules. |
| Selection | Noisy Roman-band predictions from COSMOS2025 | Compare decisions to catalog photo-z estimates under the simulation assumptions. |
| Population | Simulated by default, optionally observed | Compare redshift distributions for the same sample or reapply selection. Reference comparisons require simulations. |

The navigation tabs keep their own state. **Try in simulation** transfers a set of cuts. **Use in Population** transfers a selected sample. Switching tabs alone does neither.

### Measurements

The observed pilot uses Roman program 1062. The four-cell mosaic covers about 63 square arcminutes in six bands. RomanCAL 1.2.0 multiband detection, local tiling, PSF matching and a 0.2 arcsecond radius aperture produce signed fluxes and empirical uncertainties. Follow-up tests compare a fixed sky position with a position predicted from the detector geometry. The default quality cut excludes detector matches. Repeatability alone does not identify a galaxy or its redshift.

The baseline simulation samples 7,216 sources across seven redshift strata from 56,333 eligible sources. A smooth nonnegative spectrum fitted to up to 15 COSMOS2025 measurements is projected through Roman filters. The catalog median photo-z constrains hydrogen absorption. An aperture fraction, measured blank-sky fluctuations and a flux-dependent noise term approximate the observations. The detection threshold is applied to a catalog statistic. Image detection, deblending and real coverage gaps are only partially represented. Four draws of one galaxy share the same reference. The eight-draw variant reuses the original four draws.

### Decisions

The F087 preset searches 6.15 ≤ z < 7.69. Color selection uses the break F087 − F106, the redder color F106 − F129, a sloping boundary and signal-to-noise cuts. A weak measured F087 flux can supply a lower bound on the break. Missing flux has no such interpretation. Template fitting keeps usable signed measurements. The default fit rule tests the peak of the redshift density. The alternative integrates its weight over **redshift** in the target window. Union accepts either rule, counting overlaps once.

Under stratified sampling let H be the total weight of selected target observations. Each trial receives the source sampling weight divided by its number of trials.

| Quantity | Denominator for H | F087 baseline |
| --- | --- | ---: |
| Precision | All selected observations with a reference | 14.84% |
| Recall | Detected targets | 75.27% |
| Recovery | All targets, including missed detections | 12.45% |

The raw 274 target draws out of 489 selected draws use a different weighting. Neither fraction establishes observed sky purity. The reference also influenced the baseline simulation. These statistics are exploratory.

### Fitting and learning the prior

[Template scores](../src/pz.py) are evaluated at 601 redshifts from 0 through 15. Best single and Template average use 31 COSMOS spectra, with a nonnegative scale fitted per template. They take the largest likelihood or the equal-weight mean at fixed redshift. The other two methods fit nonnegative combinations of either 12 FSPS spectra or those 12 plus six young-galaxy templates. These are custom implementations inspired by LePHARE and EAZY. The scale and mixture coefficients are optimized. Model weights are uncalibrated.

For each observation i and bin b, define Lᵢᵦ as the bin-average original fit score. Let πᵦ be the population mass of bin b. [EM](../src/core.py) maximizes the weighted sum of log(Σᵦ πᵦ Lᵢᵦ) over all eligible fits. The dashboard divides by total training weight. Multiplying a row of L by a positive constant changes the displayed objective by a constant and leaves the updates unchanged.

1. Initialize with uniform density in z. At each iteration multiply each original Lᵢᵦ by the current πᵦ and normalize over bins for each observation.
2. Average those normalized masses over the training set with sampling weights to update π. Stop when the summed absolute change falls below 0.00001, or after 200 steps.
3. Use the current prior to stack normalized curves for the **selected** observations with valid fits. [Population](../src/evolution.py) can hold the membership fixed or select again.

For the default fixed F087 Union, EM trains on 15,157 eligible fits and the stack contains 489 observations of 272 sources. Low z means z ≤ 2.5. Other out-of-window redshifts also count against precision. The first bin covers 0 ≤ z < 0.25. The first-bin and low-z fractions both refer to the entire selected fit weight. KL compares the reference with the estimated stack in 60 bins of width 0.25. Bin width affects the comparison. The uncertainty on the change from Flat to the final KL includes zero. Early steps were examined after seeing the reference, so they do not establish an optimal stopping rule.

## Local products and optional code

Use the original V3 directory as the argument to `--products`. The app reads these components.

| Location relative to V3 | Contents |
| --- | --- |
| `config.json` | Matching configuration |
| `cache/roman/<dataset>/` | Inputs and four per-method arrays of redshift curves |
| `cache/roman/` | Template library and simulated input measurements |
| `results/<dataset>/` | Checks and prior histories, including raw variants for the observed data |
| `cache/allowlist.json`, `cache/warnings.json`, `run/sky/` | Verified image assets and quality flags |
| `../Dropout_Atlas_v3_1/em/results/` | Optional smoothed estimate |
| `../Dropout_Atlas_v3_2/run/` | Optional example labels and research report |

The seven dataset names are defined in [dashboard.py](../src/dashboard.py). The archive reader checks the matching configuration and reads precomputed products. The repository does not contain a distribution of those products. Earlier releases may reject snapshots made by a different revision.

The following source is included to document the research path. The standalone app never runs acquisition or upstream production scripts.

- [Roman](../pipeline/roman) contains the tiled measurement, geometry, source assembly and repeat checks. These expect the original survey layout with pilot manifests, reference files and RomanCAL dependencies. Acquisition helpers can download large files if explicitly run.
- [COSMOS](../pipeline/cosmos) covers projection, aperture modeling and noisy trials. It requires separate photometry, response files, PSF information, blank-aperture products and packages including pandas, ASDF, sedpy and EAZY. The original band list and configuration helpers are embedded here.
- [Grid construction](../src/pz_grid.py) needs external template spectra, a manifest, effective areas and the EAZY opacity model. The included fitting code uses the public SciPy NNLS interface. Archive mode reads the original fitted arrays.
- [EM diagnostics](../analysis) include source-level cross-fitting, alternate priors, bin decomposition and numerical checks. These scripts expect the original V3 archive via the `V3` environment variable, pandas, SciPy and a separate working directory with a writable `results` subdirectory. They write derived products. The review sequence is variants, crossfit, anatomy, stress, tail_behavior, audit, checks, then figure with matplotlib.

The quick-start tests cover the generated example and numerical kernels. They do not regenerate the survey archive or repeat the research analysis.
