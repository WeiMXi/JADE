# Third-party notices

Project source code is licensed under the MIT License ([`LICENSE`](LICENSE), Copyright (c) 2026 Aiyu Bai). Third-party libraries and datasets are covered by their own licenses below.

| Component | Upstream and retained notices |
| --- | --- |
| GLoBES 3.2.18 | [GLoBES](https://www.mpi-hd.mpg.de/personalhomes/globes/), with [globes-cmake](https://github.com/WeiMXi/globes-cmake) build integration. See [`COPYING`](vendor/globes/COPYING), [`AUTHORS`](vendor/globes/AUTHORS), and source notices (GPL v2 or later for the library sources). |
| GNU Scientific Library 2.7 | [GNU GSL](https://www.gnu.org/software/gsl/) with [AMPL/GSL](https://github.com/ampl/gsl) CMake integration. See [`COPYING`](vendor/gsl/COPYING) and source notices (GPL v3 or later for the library sources). |
| nlohmann/json 3.10.5 | [nlohmann/json](https://github.com/nlohmann/json), Copyright (c) 2013–2022 Niels Lohmann; [`LICENSE.MIT`](vendor/json/LICENSE.MIT). |

DDScan adjusted two optional upstream examples on 2026-12-08. The GLoBES plotting notebook uses its own directory, and the AMPL/GSL example expects its GSL prefix and solver-header directory from the caller.

ROOT (including Minuit2) and MPI are external dependencies and are not bundled. Binary distributions linked against GPL dependencies must follow the corresponding license terms.

## JUNO Collaboration papers and TAO presentation

The JUNO Collaboration released its [207.2-day oscillation analysis](https://arxiv.org/abs/2609.37895v1) and [TAO commissioning analysis](https://arxiv.org/abs/2610.23331v1) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Spectra in `data/inputs/observation.root` were digitized from these papers. Yichen Li presented the TAO nonlinearity plot on slide 18 of [First Results of JUNO-TAO](https://indico.global/event/15740/contributions/155562/attachments/72398/140381/First%20Results%20of%20TAO%20NEUTRINO%202026%20v3.pdf) (no explicit reuse license is stated on the slides). See [DATA.md](DATA.md) for the calibration and interpolation used in the distributed curves.

## Daya Bay Collaboration data

The two files in [`data/daya-bay/2025/`](data/daya-bay/2025/) are unmodified ancillary files by F. P. An et al. (Daya Bay Collaboration), *Comprehensive Measurement of the Reactor Antineutrino Spectrum and Flux at Daya Bay*, Phys. Rev. Lett. **134**, 201802 (2025), [DOI:10.1103/PhysRevLett.134.201802](https://doi.org/10.1103/PhysRevLett.134.201802). The source is the [arXiv:2501.00746v2 submission and its ancillary files](https://arxiv.org/abs/2501.00746v2), under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). Preserve this attribution, the source and license links, and identify any changes when redistributing adaptations. See [`DATA.md`](DATA.md) for the inputs and derivation.

The DDScan low-energy correction is derived from Fig. 6 of F. P. An et al. (Daya Bay Collaboration), *Improved measurement of the reactor antineutrino flux and spectrum at Daya Bay*, Chinese Physics C **41**, 013002 (2017), [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/), [DOI:10.1088/1674-1137/41/1/013002](https://doi.org/10.1088/1674-1137/41/1/013002).

## GLoBESfit reactor inputs

The four isotope spectra and the IBD cross-section table are copied byte for byte from J. M. Berryman and P. Huber’s GLoBESfit v1.0.3b into `data/flux/` and `data/xsection/`. The upstream README describes the software as GPL and asks users to credit the original data sources. [Release](https://github.com/JMBerryman/GLoBESfit/releases/tag/v1.0.3b) · [Berryman and Huber](https://arxiv.org/abs/2005.01756) · [Vogel and Beacom](https://arxiv.org/abs/hep-ph/9903554)

## Geoneutrino source spectra

The DDScan U-238 and Th-232 visible-energy templates are derived from Sanshiro Enomoto’s decay-chain spectra using DDScan’s IBD weighting and JUNO detector response. The published source tables are available from [Enomoto’s spectrum page](https://www.awa.tohoku.ac.jp/~sanshiro/research/geoneutrino/spectrum/). The response folding and normalization are described in [DATA.md](DATA.md#juno-geoneutrino-templates).
