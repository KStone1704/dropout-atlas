# From a dropout candidate to N(z)

Run `python atlas.py` and open the address printed by the server. **Restart demo** restores the initial source, selection and population settings. Each tab otherwise remembers its own state.

## 1. What made the source a candidate?

Start with **SIM-0444** in the synthetic field. Its F087 flux is much lower than its F106 flux. The white point in the color diagram marks the source. Move the diagonal boundary and watch the candidate markers change. Use **Reset cuts** to return to the original color criteria.

- **Color selection** combines three color inequalities with red-side detection and blue-side non-detection criteria. A faint dropout measurement can supply a lower limit on the break color. The arrow marks that limit.
- **Photometry** shows all six signed measurements with their uncertainties. The squares give the fitted band fluxes. Turn on **Show low-z alternative** to compare the best model constrained to z ≤ 2.5.
- **Redshift inference** shows the PDF and its integrated weight in the target interval. **Compare fits** keeps the prior flat to isolate the effect of the template model.

From **Examples**, choose **Ambiguous solution**. In this seeded example, SIM-0768 has a peak at z ≈ 6.33. Its input redshift is about 1.27. The photometry alone permits a misleading high-redshift solution. The simulated redshift and noise draws are available through **Input model** and are excluded from fitting.

### How the image and fits relate

The browser draws an illustrative light profile at each simulated detection, with each band’s intensity set by the positive part of its noisy flux. The RGB view pairs F062 and F087 in blue, F106 and F129 in green, and F158 and F184 in red. Coordinates, stars, faint background sources and display noise are generated for visualization. **Layers → All detections** marks the clickable catalog. The six cutouts and field share the same image buffers.

The photometry originates in a catalog simulation. The display circles illustrate scale. Photometric fitting never reads pixel colors or clips negative measurements. No detector simulation or image recovery experiment runs in this demo.

Each spectrum has a smooth break near either 121.6 or 400 nm. The mock galaxies vary in slope, break strength and band flux. Both generation and fitting approximate the filters by top hats. The grid runs from z = 0 to 15 with a spacing of 0.025.

| Method | At each trial redshift |
| --- | --- |
| Best single | Fit one nonnegative scale per template and retain the best likelihood. |
| Template average | Average those likelihoods with equal template weights. |
| Blue pair | Fit a nonnegative mixture of two 121.6 nm break shapes. |
| Mixed pair | Fit one 121.6 nm and one 400 nm break shape together. |

The pair fits use the exact two-variable nonnegative least-squares solution. Their restricted template sets are useful for exploring model dependence. They can miss plausible alternatives.

## 2. Which candidates do we miss?

Select **Test in Selection** with F087 and the Flat prior. This copies the criteria, leaving the interactive field separate from the evaluation sample. The validation generator uses a different seed, 640 galaxies and four independent noisy observations per galaxy. All four share the same noiseless spectrum. The detection proxy combines positive band signal-to-noise ratios in quadrature and requires a value of at least 6.4.

**Original union** includes detections that pass the colors or whose Template average posterior mode falls in the target window. **Intersection** on the chart reveals the corresponding operating points for sources passing both. Select a point or a rule to change the active sample.

- Precision divides selected targets by all selected observations.
- Recall divides selected targets by detected targets.
- End-to-end recall divides selected targets by all targets, including non-detections.

**By magnitude** groups observations by input F106 magnitude. Within each bin, detection completeness times recall among detected targets gives end-to-end recall. Sparse bins have uncertain rates.

The second preset maximizes F₂ over 19 thresholds on the probability integrated inside the window. It favors recall. The F₂ dialog also reports pooled held-out results from five folds grouped by galaxy ID. The original union is a separate baseline. Neither threshold nor performance estimates transfer to a real survey.

## 3. How does the redshift prior affect N(z)?

Choose **Original union → Use in Population**. The reference curve counts the input redshifts of the selected trials. The Flat curve stacks their normalized photo-z PDFs. The two can disagree even when the individual curves look narrow.

EM fits the redshift bin fractions to the photometry of **all detections**. The E-step multiplies each original likelihood by the current prior and normalizes it. The M-step averages those bin probabilities over detections. Each iteration then stacks the posteriors of the **same selected candidates**. The reference histogram is reserved for evaluation.

Compare learning widths of 0.25, 0.5 and 1.0 in redshift. Each curve is displayed on the same 0.25 grid. Increasing the parent log likelihood need not reduce the KL divergence from the selected reference histogram to the stack. The low-redshift fraction at z ≤ 2.5 covers only a subset of out-of-window objects.

Changing the data source to **Synthetic sky** learns a separate prior on the field and hides its reference labels. Return to **Validation sample** for comparisons to the input distribution.
