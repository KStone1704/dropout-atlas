# Dropout Atlas

Follow one galaxy from six bands of photometry to a candidate list, then explore how a redshift prior changes the inferred distribution of that list.

I built Dropout Atlas during the Roman Rally to understand how astronomers select Lyman-break galaxies. This repository includes a **standalone synthetic demo** of the three workspaces in the recording. It generates the sky, photometry, template fits and validation sample locally. No survey data, credentials or research archive are needed.

![Synthetic Sky viewer with a selected source, six band cutouts, a color diagram and adjustable selection criteria](docs/preview.jpg)

## Run locally

Use Python 3.11 or newer. From the repository root on macOS or Linux, run

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python atlas.py
```

On Windows, create the environment with `py -m venv .venv` and activate it in PowerShell with `.\.venv\Scripts\Activate.ps1`. Use the same pip and launch commands.

Open [127.0.0.1:8736](http://127.0.0.1:8736/) in a desktop browser. If the port is busy, run `python atlas.py --port 8740` and follow the printed address. After installation the viewer works offline. Ctrl+C stops the server.

## Try two candidates

1. **Sky viewer** opens on **SIM-0444**. Look for the flux increase between F087 and F106. Click a cutout to change the displayed band. In **Photometry**, turn on **Show low-z alternative**. In **Redshift inference**, compare the four fits.
2. Choose **Examples → Ambiguous solution**. For **SIM-0768**, the strongest peak is inside the F087 window but only about 41% of the PDF lies there. Open **Input model** to check the simulated redshift. Try switching the selection rule from a peak to integrated weight.
3. **Selection** evaluates the rules on a separate simulation. Compare Union and Intersection, then switch to **By magnitude** to see which targets disappear before selection.
4. Under **Original union**, click **Use in Population**. Move from Flat through the EM steps. The prior is learned from all detections. The candidate list stays fixed. Compare the change in the parent likelihood with the change in the selected sample’s N(z).

[Walkthrough and model assumptions](docs/walkthrough.md) · [Synthetic catalog and templates](demo/synthetic.py) · [Selection and EM](demo/products.py)

## What differs from the recording?

| | Standalone demo | Rally analysis |
| --- | --- | --- |
| Sky | Rendered from simulated signed fluxes | Roman EDFS-a images and aperture photometry |
| Source checks | Input redshift, noiseless fluxes and noise draws | Cross-visit and detector checks |
| Template fitting | Eight analytic spectra and two restricted pair fits | External spectral libraries and nonnegative mixtures |
| Validation | 640 model galaxies with four noise draws each | COSMOS2025-based simulations and an image injection check |
| Threshold search | 19 integrated probability thresholds with grouped validation | Broader search over color and template criteria |

The demo uses the same F087 target interval, 6.15 ≤ z < 7.69. Other dropout bands are available in the viewer. The mock source mix, spectra, noise and detection rule are illustrative. Counts, fitted redshifts, threshold choices and EM trajectories differ from the recording. A high model probability alone cannot confirm a galaxy’s redshift.

## Development

```sh
python -m unittest discover -s tests -v
```

The default app lives in [demo](demo). The earlier [processing scripts](pipeline), [diagnostics](analysis), [V3 backend](src) and [V3 frontend](run) are retained for method review. Those research scripts require additional software and external inputs. The older minimal simulation is available via `python atlas.py --legacy-demo`. See the [V3 archive notes](docs/methods.md) for the optional `--products` mode.

## Acknowledgments

Thanks to Eric, Jesse, JF, Leo, TQ and everyone at the Stanford offsite for their time and discussions. JF and Leo’s Lyman-break galaxy project inspired the viewer. Conversations about photometric redshifts and the N(z) challenge motivated the population analysis.
