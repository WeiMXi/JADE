# JADE — DDScan (Dark Dimension Scan)

**JADE** (*JUNO Analysis of Dark-dimensions & Exotics*) code repository. Provides JUNO+TAO vacuum Dark Dimension (DD) oscillation scans, a 207.2-day standard-oscillation solar grid, and JUNO/TAO spectrum export. DDScan probes a 5D dark dimension with Kaluza–Klein (KK) sterile neutrino modes over the extra-dimension radius *R* and lightest-tower mass parameter *μ* (*μ*₁*R* in NO, *μ*₃*R* in IO). Most runtime inputs are bundled in `data/`; the ~205 MiB TAO leakage response file ([`TAO_223.15K_FV800_FV650_100M.root`](https://github.com/WeiMXi/TAOEnergyLeakage/releases/download/v1.0.0/TAO_223.15K_FV800_FV650_100M.root)) is hosted separately in TAOEnergyLeakage v1.0.0 and downloaded automatically as `data/inputs/leakage.root` during `cmake --build` (see [DATA.md](DATA.md) for sources, SHA-256, and formats).

## Build and check

Use GCC 15 or an equivalent C++23 toolchain, ROOT 6.30+ with Minuit2, MPI, and CMake 3.21+.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DDDSCAN_GSL_PROVIDER=BUNDLED
cmake --build build --parallel 8
bash scripts/run.sh verify
bash scripts/run.sh check-dd
```

By default, `cmake --build` downloads `data/inputs/leakage.root` from the release URL if it is missing and verifies its SHA-256. For offline builds, place the file at `data/inputs/leakage.root` beforehand or pass `-DDDSCAN_FETCH_LEAKAGE=OFF` (use `-DDDSCAN_LEAKAGE_URL=...` to override the URL).

For a short end-to-end test, run a four-point solar grid in a fresh directory:

```bash
mkdir -p results
MPI_RANKS=2 bash scripts/run.sh solar results/quick --sin2-steps 2 --dm21-steps 2
```

The wrapper uses `mpiexec` by default. Use `MPI_LAUNCHER=srun` inside an existing Slurm allocation if appropriate for the site's MPI build. `MPI_RANKS` changes the scan rank count; `DDSCAN_BIN_DIR` and `DDSCAN_INPUT_DIR` override the build and data locations.

## 207.2-day solar fit and spectrum export

```bash
mkdir -p results
MPI_RANKS=16 bash scripts/run.sh solar results/solar

# Choose an accepted point listed in results/solar/scan.tsv.
POINT=0   # replace with the desired accepted index
bash scripts/run.sh spectra results/standard \
  --parameters "results/solar/point_${POINT}_parameters.tsv"
python3 -B scripts/plot_spectrum.py \
  results/standard_standardosc_juno_spectra.tsv results/juno.svg
```

The default grid is 11×25. Extra options override the grid or model inputs; use `--fit` for a free solar fit. Spectrum export holds the supplied 31 outer parameters fixed and solves the inner profile. Plotting requires NumPy and Matplotlib and outputs SVG.

Both analyses use the combined `juno/prefit/geo` shape in `observation.root` and fit its normalization. For the Enomoto U/Th comparison, append `--geo data/matched/geo_templates.root` to both the solar fit and its spectrum export or replay. The comparison also profiles the Th/U ratio.

For the 207.2-day normal-ordering fit, the combined geo spectrum gives sin²θ₁₂ = 0.29961 (1σ interval 0.29369–0.30564), Δm²₂₁ = 7.40846 × 10⁻⁵ eV² (7.33047–7.48524 in the same units), and minimum joint χ² = 521.06534. Each one-dimensional interval profiles the other solar parameter and the nuisance parameters at Δχ² = 1.

## Vacuum Dark Dimension scan (DDScan)

```bash
SM_RANKS=32 MPI_RANKS=64 bash scripts/run.sh dd results/dd
python3 -I scripts/collect_ddscan_points.py \
  results/dd/NO/massless/juno/profile.points --out results/dd-collected
```

The wrapper prepares a standard-oscillation reference cache, then scans NO/IO × three bulk-mass benchmarks (`massless`, `half-mass`, `all-mass`) × JUNO/TAO/joint over a 20×20 (*R*, *μ*) grid (0.1–40 μm, 10⁻⁴–1) with 40 KK modes and five starts of up to 5000 calls each. Set `R_STEPS` and `MU_STEPS` to change the grid size. Use a fresh output directory. Logs are in `prepare.log` and `scan.log`. Point collection also works after an interrupted scan. The DD scanner outputs its own standard and best-fit spectra at its own fit parameters, which may differ from the matched standard-oscillation fit.

Check the `quality` column before interpreting DD exclusion contours. A value of 0 indicates a repeated usable minimum, 1 a single usable minimum or a call-limited fit meeting the EDM criterion, 2 a finite unconverged fit, and 3 a failed or invalid point. The table header records the thresholds. Check `flux_inner_quality` separately (0 indicates success).

See [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for code and dependency licensing.
