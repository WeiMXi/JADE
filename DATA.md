# Scientific input inventory

Run `bash scripts/run.sh verify` to check the bundled inputs.

## JUNO and TAO

| Input | Origin and use |
| --- | --- |
| `inputs/observation.root` | The author digitized spectra from figures in papers and presentations and assembled the histograms for this analysis. The file contains the JUNO candidate and five background spectra, the TAO reactor-on and exposure-scaled reactor-off spectra, and numerical detector and exposure parameters. |
| `inputs/nonlinearity.root` | The JUNO response uses the GEPRiS model described in [R. C. Mandujano’s UC Irvine dissertation](https://escholarship.org/uc/item/2ds6971z), with a project approximation to its covariance. For TAO, the analysis interpolates the nominal response and five variations on a common deposited-energy grid. The measurement and presentation used for context are listed below. |
| `inputs/leakage.root` | The author generated 100 million IBD events in Geant4. The file contains FV800 and FV650 maps and the selected weighted moments. The conditional response includes flow bins in the normalization. The simulation settings are recorded in `Metadata/manifest`. The source cross section follows [Tomalak et al.](https://arxiv.org/abs/2512.07956). |
| `inputs/detector.json`, `matched/model.tsv` | Model settings, including relative energy-scale uncertainties of 0.5% (JUNO) and 0.6% (TAO). The rate scales and pileup prescription are analysis choices. |
| `experiments/` | GLoBES configurations, binning, efficiencies, reactor isotope spectra, and cross sections. The inline JUNO counts reproduce the digitized observation with a leading empty bin. The IBD cross-section table cites Vogel and Beacom in its header. |
| `matched/` | The standard-oscillation fit uses four isotope spectra, optional U and Th comparison templates, and a low-energy correction derived from Fig. 6 of the [Daya Bay spectrum paper](https://arxiv.org/abs/1607.05378). The Daya Bay prompt operator is described below. |

Both fits use the U235, U238, Pu239 and Pu241 spectra to construct the reactor signal. Both fits read all five default JUNO background shapes from `observation.root`, including the combined reconstructed-energy shape `juno/prefit/geo`. The geoneutrino normalization floats. In the standard-oscillation fit, supplying `--geo data/matched/geo_templates.root` replaces this single shape with the Enomoto U/Th mixture and enables the Th/U ratio pull (coordinate 30, fixed at zero by default).

The JUNO histogram contains 8,294 candidates for 207.2 days. The digitized TAO spectra contain 90,280 on counts and the equivalent of 11,970 off counts before exposure scaling. The stored off spectrum is multiplied by `alpha = 31.3/29.4`, and its per-bin variance is `alpha² N_off`. Section 8 and Table 3 of the TAO commissioning paper give exposures of 31.3 and 29.4 days and candidate rates of 2,900 ± 10 and 419 ± 4 counts/day (on and off, respectively). Multiplying the published central rates by the exposures gives approximately 90,770 and 12,319 candidates. The bundled fit uses the digitized histogram integrals given above. For the measurements and the TAO presentation, see the [JUNO oscillation paper](https://arxiv.org/abs/2609.37895), the [TAO commissioning paper](https://arxiv.org/abs/2610.23331), and [Yichen Li’s Neutrino 2026 talk](https://indico.global/event/15740/contributions/155562/).

The reactor model groups the cores into effective sources. The near-source fission fractions follow the [JUNO benchmark](https://arxiv.org/abs/2405.18008), and the distant group uses the near-detector average fractions in the [Daya Bay analysis](https://arxiv.org/abs/2501.00746v2). These fractions specify the isotope mixture. The effective powers use CGN operational reports and the [IAEA Power Reactor Information System](https://pris.iaea.org/). The vacuum DD scan uses the IC24 with SK atmospheric-data column of the [NuFIT 6.0 parameter table](https://www.nu-fit.org/sites/default/files/v60.tbl-parameters.pdf). This release predates the JUNO oscillation measurements. The matched solar fit leaves both solar parameters free.

The four isotope tables in each GLoBES experiment directory and the four renamed copies in `matched/flux` match the summation-model tables in GLoBESfit v1.0.3b byte for byte. Both GLoBES IBD cross-section tables also match that release. Cite J. M. Berryman and P. Huber when using these inputs and retain the Vogel–Beacom credit for the cross section. [Versioned GLoBESfit release](https://github.com/JMBerryman/GLoBESfit/releases/tag/v1.0.3b) · [GLoBESfit paper](https://arxiv.org/abs/2005.01756)

The JUNO stopping-power, Cherenkov and 511-keV secondary-electron inputs come from [GEPRiS](https://github.com/robx97/GEPRiS). The analysis reconstructs the parameter covariance from the dissertation's correlation plot.

The TAO nominal curve and Pull 0–4 were digitized from the right panel of slide 18 of [Yichen Li’s Neutrino 2026 presentation](https://indico.global/event/15740/contributions/155562/attachments/72398/140381/First%20Results%20of%20TAO%20NEUTRINO%202026%20v3.pdf). The slide labels the axes E_rec and E_rec/E_true. As an approximation, the fit uses the plotted energy coordinates directly on the deposited-energy grid and interprets the ratios as E_vis/E_dep.

The reconstruction also uses a separate set of reference curves tabulated from 1.022 to 11.992 MeV. A public release of this calibration has not been identified. We hold the reference fixed at its nearest endpoint outside that interval. Where each digitized curve overlaps the reference, we smooth their difference with a Gaussian of width 0.12 MeV. Beyond the overlap, the residual transitions over 0.5 MeV to a sinusoid with amplitude 0.00015 and period 2.8 MeV. This extrapolation is a modeling choice. We add the residual to the reference and linearly interpolate the six resulting curves onto a common 1–12 MeV grid.

The experiment definitions and binning are analysis configurations. In the DD fit, the near and distant reactor flux normalizations include factors of 1.1694017540812671 and 1.1694142769997673. Each preserves its group’s nominal unoscillated event integral before detector response, using the configured fission fractions. All four isotope channels in each group have unit pre-smearing weights. The matched fit uses fixed near and distant rate scales of 1.0065471437108333 and 0.8599324220409674. Its separate low-energy correction still acts on both groups.

Redistribution terms still need confirmation for the TAO reference calibration, the Enomoto-derived templates and the third-party tables where the upstream release gives no table-specific terms. The observation histograms are the author's digitizations of the cited papers and presentation.

## JUNO geoneutrino templates

The two optional comparison histograms in `matched/geo_templates.root` start from Sanshiro Enomoto’s published U-238 and Th-232 decay-chain antineutrino spectra. The input intensity is per keV per parent-chain decay. [Enomoto, *Geoneutrino Spectrum and Luminosity*](https://www.awa.tohoku.ac.jp/~sanshiro/research/geoneutrino/spectrum/)

1. Treat each 1-keV source bin as constant and integrate at the two half-bin midpoints. Above the 1.806 MeV threshold, weight the spectrum by the leading-order IBD factor `E_e p_e`, with `E_e = E_nu − 1.29333236 MeV` and electron mass 0.51099895 MeV.
2. Map `E_nu − 0.784 MeV` through the nominal matched JUNO positron nonlinearity from `inputs/nonlinearity.root` at zero pulls, on the current energy scale. For visible mean μ in MeV, smear with a Gaussian of width `sqrt(a²μ + b²μ² + c²)` using `juno_resolution` in `matched/model.tsv`.
3. Include the matched pileup component (5% fraction, 0.156 MeV endpoint): for this component shift the Gaussian mean by `0.156 x` MeV using 24 equally spaced midpoints on (0,1) with weights proportional to `sqrt(x) (1−x)²`. Integrate the response over 560 bins of width 20 keV spanning 0.8–12 MeV.
4. Normalize each histogram separately to unit integral in this window. `GeoNuU238` and `GeoNuTh232` store probabilities per bin. The fit sets the overall geoneutrino rate and detected Th/U ratio separately. The normalization removes the absolute geophysical flux. Generation uses no site-dependent oscillation weights. During the matched fit the U and Th shapes stay fixed at nominal response as detector parameters vary. The four other JUNO backgrounds also use fixed reconstructed-energy shapes.

## Daya Bay prompt-spectrum constraint

The two public tables are ancillary files from F. P. An et al. (Daya Bay Collaboration), *Comprehensive Measurement of the Reactor Antineutrino Spectrum and Flux at Daya Bay*, Phys. Rev. Lett. **134**, 201802 (2025). The analysis uses the 25 Total prompt bins, their marginal covariance, and the detector response on a 255-bin true-energy grid from 1.806 to 12 MeV. The release operator uses the four isotope spectra in `data/matched/flux`. [Paper](https://doi.org/10.1103/PhysRevLett.134.201802) · [Version 2 and ancillary files](https://arxiv.org/abs/2501.00746v2) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

To regenerate the operator in a new file with NumPy:

```sh
mkdir -p results
python3 -B scripts/prepare_dyb_prompt.py data/daya-bay/2025 data/matched/flux results/dyb_prompt_operator.dat
```

## Input formats: 207-day standard oscillation

| Argument | Format |
| --- | --- |
| `--data` | Standardized ROOT spectra: JUNO observed counts, analysis bins, backgrounds, and exposure; TAO reactor-on/off counts, exposure, selection, and backgrounds. |
| `--nl`, `--leakage` | Nonlinearity calibration curves/modes and the TAO leakage response. |
| `--flux-dir` | `U235.dat`, `U238.dat`, `Pu239.dat`, `Pu241.dat`; at least five columns, with true energy in GeV in column 1 and flux in column 5. |
| `--model-config` | Numerical model configuration for the supplied input set. |
| `--dyb-prompt-file` | Daya Bay prompt operator generated for the same source basis, as above. |
| `--geo` (optional) | Separate U/Th templates for a shape comparison. Use the same option when exporting or replaying that fit. |
| `--low` | Two-column low-energy correction (exact grid energy in MeV, multiplicative factor). |

`--model-config` is a whitespace-separated `key value...` file, with one row per key, no header, and optional `#` comments. The loader requires each key exactly once:

- Exposure and normalization: `juno_days`, `juno_efficiency`, `juno_protons`, `juno_norm_sigma`, `juno_near_rate_scale`, `juno_far_rate_scale`, `tao_on_days`, `tao_off_days`, `tao_efficiency`, `tao_efficiency_sigma`, `tao_protons`, `tao_rate_scale`.
- Reactor and detector: `near_power_gw`, `near_baseline_km`, `far_power_gw`, `far_baseline_km`, `tao_power_gw`, `tao_baseline_km`, `density_mean`, `density_sigma` (g/cm³), `juno_scale_sigma`, `tao_scale_sigma`, `pileup_fraction`, `pileup_endpoint_mev`, `geo_th_u_ratio`, `geo_th_u_sigma`.
- `background_rates`, `background_sigmas`, `background_shape`: five values in order `lihe geo wr bipo214 other`. Rates and their normalization uncertainties are per day; `inf` is permitted in `background_sigmas` for an unconstrained rate.
- `juno_resolution`, `juno_resolution_sigmas`, `tao_resolution`, `tao_resolution_sigmas`: three resolution coefficients or absolute uncertainties in `a b c` order, for `sigma/E = sqrt(a²/E + b² + c²/E²)` with `E` in MeV.
- `near_fission_fractions`, `far_fission_fractions`, `tao_fission_fractions`: four fractions (`U235 U238 Pu239 Pu241`) summing to one. Efficiencies and fractional quantities are not percentages.

The spectrum input uses `juno/data`, `juno/prefit/{lihe,geo,wr,bipo214,other}`, `tao/data` (on counts), and `tao/background` (off counts scaled to the on exposure). Match bin edges and include the empty 0–0.7 MeV JUNO pad. The geo file supplies `GeoNuU238` and `GeoNuTh232` visible-energy spectra. The 255 rows in the low-energy correction sample the centers `1.806 + (k + 0.5) * (12 - 1.806) / 255` MeV (`k=0,...,254`).

The [207.2-day JUNO analysis](https://arxiv.org/abs/2609.37895) and the [TAO commissioning and first-results paper](https://arxiv.org/abs/2610.23331) document the measurements. The references do not establish redistribution rights or supply the exact standardized spectra and calibration inputs in the required runtime formats.

## Input formats: conventional vacuum DDScan

Supply the standardized observed spectra/backgrounds, exposure, selection and reactor metadata via `--juno-input` / `--tao-input`; supply nonlinearity (`--juno-nl-input`) and the TAO leakage response (`--tao-leakage-input`) separately. `--detector-config` takes JSON with exactly `juno_energy_scale_relative_uncertainty` and `tao_energy_scale_relative_uncertainty`, each a finite fraction in `[0, 1)`. Check input object names and axes against the loaders in `src/JUNO@2026/JUNE/DDOSC2/JointAnalysisInputs2026.c++` and `src/JUNO_2511/StrandardOSC/TAOChiSquare2026.c++`.

Keep the following GLoBES files under `DDSCAN_DATA_DIR`, with relative paths preserved (`{…}` denotes a list of filenames):

- `experiments/JUNO@2026/JUNE/{JUNO_June.glb,DayaBay_June.glb,binsize.inc,observed_data.inc}`, `flux/Pure_{U235,U238,Pu239,Pu241}_SM.dat`, and `Xsection/IBDNew.dat` in the same experiment directory.
- `experiments/JUNO_2511/TAO_2026.glb` and `experiments/JUNO_2405/{flux/Pure_{U235,U238,Pu239,Pu241}_SM.dat,Xsection/IBDNew.dat}`.

DD ROOT schema summary:

- `juno/data` and `juno/prefit/{lihe,geo,wr,bipo214,other}`: selected-count `TH1` with common 157-bin axis in MeV. Edges are `0, .7`, then `.94 + .04*i` for `i=0..143`, then `6.74, 6.82, 6.9, 7, 7.1, 7.2, 7.4, 7.62, 7.86, 8.12, 8.46, 12`. The padding and flow bins are zero. The observation has integer counts summing to `juno/NumberOfIBDCandidates`.
- JUNO requires `TParameter<double>` keys under `juno/`: `LivetimeDays`, `NumberOfIBDCandidates`, `efficiency/Combined`, `efficiency/CombinedRelativeUncertainty`, `reactor_uncertainties/ThermalPowerRelativeUncertainty`, and `prefit/<component>_rate_error` (relative). Optional: `prefit/<component>_shape_error`, `prefit/geo_rate_unconstrained_in_fit`.
- `tao/data` is the on-count spectrum; `tao/background` is the off spectrum scaled to the on exposure, with stored bin errors. Both use the same MeV axis and zero flows. TAO requires `TParameter<double>` keys under `tao/`: `rates/{DAQOnDays,DAQOffDays,CandidateRateOffCPD,CandidateRateOffUncertaintyCPD}` and `selection/Total/{Efficiency,AbsoluteUncertainty}`.
- Both detector resolution directories (`juno/resolution`, `tao/resolution`) supply `a,b,c,a_uncertainty,b_uncertainty,c_uncertainty`. The reactor directories (`juno/reactors/{near_group,distant_group}`, `tao/reactor`) each supply `Baseline_m`, `Baseline_km`, `ThermalPower_GW`, and `FissionFraction_{U235,U238,Pu239,Pu241}` as `TParameter<double>`.
- Nonlinearity: `TGraph` objects `JUNO/{stopping,cherenkov}`, `TAO/{nominal,pull0,pull1,pull2,pull3,pull4}` (common increasing MeV grid for TAO); `TH1D` `JUNO/parameters` (`A,kB,fC,kI`) and `JUNO/gamma511`; `TH2D` `JUNO/covariance_COLOR_APPROX` (4×4 positive-definite approximation, not an official prior).
- Leakage: `Normalized/Energy_leakage_FV800` (`TH2`). DD additionally requires `Metadata/manifest` (`TObjString`) and the matching weighted moments and denominators, as specified by `leakage_contract()` in `TAOChiSquare2026.c++`. Conditional probabilities are `W/D`, with the denominator including the Y flows; do not apply the selection efficiency a second time to the matrix.

The default run uses the bundled configurations. When overriding them, do not substitute the included Daya Bay measurement for the isotope reference fluxes or treat published plots as substitutes for the required detector-level inputs. Asimov mode changes the observation used by the likelihood; it does not supply missing detector/model inputs.
