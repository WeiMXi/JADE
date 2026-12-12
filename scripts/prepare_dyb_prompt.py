#!/usr/bin/env python3
"""Build the 2025 Total prompt operator from pinned arXiv:2501.00746v2 ancillary files."""

import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

FloatArray = NDArray[np.float64]
FORMAT = "DYB2025_TOTAL_PROMPT_V3"
CONVENTION = (
    "arXiv:2501.00746v2;Total;chol-whitened;true-reco-exact-overlap;Enu-1.806-12MeV-255;"
    "LO-IBD;fractions-U235-U238-Pu239-Pu241=0.564,0.076,0.304,0.056;units=1e-43cm2/MeV/fission"
)
ATTACHMENT_PAIR_ID = "cf35e0cc698a9bc5e54d9a285c0a5cad"
FLUX = (("U235", 0.564), ("U238", 0.076), ("Pu239", 0.304), ("Pu241", 0.056))


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def overlaps(target: FloatArray, source: FloatArray) -> FloatArray:
    """Return exact intersection lengths, with target bins in rows."""
    return np.maximum(
        0, np.minimum(target[1:, None], source[None, 1:])
        - np.maximum(target[:-1, None], source[None, :-1]),
    )


def build(ancillary: Path, flux_dir: Path) -> tuple[FloatArray, FloatArray, FloatArray]:
    """Return L^-1 A and L^-1 y for the public Total covariance block C = L L^T."""
    tables = [(ancillary / name).read_bytes() for name in
              ("DYB_prompt_spectra.txt", "DYB_response_matrix.txt")]
    pair_id = sha256(b"".join(sha256(table).digest() for table in tables)).hexdigest()[:32]
    require(pair_id == ATTACHMENT_PAIR_ID, "Unexpected Daya Bay ancillary revision")
    prompt, response_lines = (table.decode("ascii").splitlines() for table in tables)
    require(prompt[94].strip() == "# Total" and "10^{-43}/MeV/fission" in prompt[95]
            and "10^{-86}/MeV^2/fission" in prompt[123], "Unexpected spectrum block or units")
    bins = np.loadtxt(prompt[96:121])
    require(bins.shape == (25, 4) and np.isfinite(bins).all()
            and np.array_equal(bins[1:, 0], bins[:-1, 1]), "Invalid Total bin table")
    prompt_edges = np.r_[bins[:, 0], bins[-1, 1]]
    widths = np.diff(prompt_edges)
    require(np.all(widths > 0) and np.all(bins[:, 2:] > 0), "Invalid Total edges or yields")
    data = bins[:, 2]
    joint_cov = np.loadtxt(prompt[124:199])
    require(joint_cov.shape == (75, 75) and np.isfinite(joint_cov).all(), "Invalid 75-bin covariance")
    cov = joint_cov[50:, 50:]  # Marginal Total block, not conditioned on isotope spectra.
    require(np.array_equal(cov, cov.T) and np.all(cov.diagonal() > 0), "Invalid Total covariance symmetry/variance")
    np.testing.assert_allclose(np.sqrt(cov.diagonal()), bins[:, 3], atol=5e-5, rtol=0)
    chol = np.linalg.cholesky(cov)

    width = (12.0 - 1.806) / 255
    source_edges = 1.806 + np.arange(256) * width
    centers = 1.806 + (np.arange(255) + 0.5) * width
    mixture = np.zeros_like(centers)
    for name, fraction in FLUX:
        raw = (flux_dir / f"{name}.dat").read_bytes()
        table = np.loadtxt(raw.decode("ascii").splitlines())
        require(table.ndim == 2 and table.shape[1] >= 5 and np.isfinite(table).all()
                and np.all(np.diff(table[:, 0]) > 0) and np.all(table[:, 4] >= 0), f"Invalid reference flux {name}")
        mixture += fraction * np.interp(centers, table[:, 0] * 1000, table[:, 4], left=0, right=0)
    ee = centers - 1.29333236
    reference = (0.0952e-42 / 1e-43) * np.maximum(ee, 0) * np.sqrt(np.maximum(ee**2 - 0.51099895**2, 0)) * mixture

    # The ancillary header's row/column labels appear reversed. Numerically,
    # printed rows normalize at physical true energies, not columns; true row
    # 80 peaks at reconstructed bin 64 (~0.8 MeV lower). Do not renormalize tails.
    response = np.loadtxt(response_lines)
    response_edges = np.arange(241) * 0.05
    require(response.shape == (240, 240) and np.isfinite(response).all()
            and np.all(response >= 0) and np.all(response[:36] == 0)
            and np.argmax(response[80]) == 64, "Invalid response axis/entries")
    np.testing.assert_allclose(response.sum(axis=1)[36:220], 1, atol=1.2e-5, rtol=0)
    true_overlap = overlaps(response_edges, source_edges)
    prompt_overlap = overlaps(prompt_edges, response_edges)
    np.testing.assert_allclose(true_overlap.sum(axis=0), width, atol=1e-14, rtol=0)
    np.testing.assert_allclose(prompt_overlap.sum(axis=1), widths, atol=1e-14, rtol=0)
    aggregation = prompt_overlap / np.diff(response_edges)[None, :] / widths[:, None]
    operator = (aggregation @ response.T @ true_overlap) * reference
    white_operator = np.linalg.solve(chol, operator)
    white_data = np.linalg.solve(chol, data)
    require(np.linalg.matrix_rank(white_operator) == 25, "Rank-deficient Total operator")

    weights = widths @ operator
    for name, alpha, q in (("q1", 1.0, np.ones(255)), ("trial", 1.17, np.linspace(1.2, 0.8, 255))):
        signal = operator @ q
        residual = alpha * signal - data
        white_signal = white_operator @ q
        white_residual = alpha * white_signal - white_data
        score = white_residual @ white_residual
        direct = np.linalg.solve(cov, residual)
        gradient = 2 * white_signal @ white_residual
        np.testing.assert_allclose(score, residual @ direct, atol=1e-9, rtol=1e-12)
        np.testing.assert_allclose(gradient, 2 * signal @ direct, atol=1e-8, rtol=1e-10)
        np.testing.assert_allclose(2 * alpha * (white_operator.T @ white_residual),
                                   2 * alpha * (operator.T @ direct), atol=1e-8, rtol=1e-10)
        direction = np.linspace(-0.7, 0.3, 255)
        np.testing.assert_allclose(2 * alpha**2 * (white_operator.T @ (white_operator @ direction)),
                                   2 * alpha**2 * (operator.T @ np.linalg.solve(cov, operator @ direction)),
                                   atol=1e-8, rtol=1e-10)
        print(f"{name} alpha={alpha:g} yield={alpha * (weights @ q):.12g} chi2={score:.12g} dchi2/dalpha={gradient:.12g}")
    print(f"data yield={widths @ data:.12g} uncertainty={np.sqrt(widths @ cov @ widths):.12g}")
    print(f"covariance condition={np.linalg.cond(cov):.8g}, rank=25")
    return white_operator, white_data, mixture


def main() -> None:
    """Generate and check an operator before writing it to a new file."""
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("ancillary", "flux_dir", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    try:
        operator, data, mixture = build(args.ancillary, args.flux_dir)
        with args.output.open("x", encoding="ascii", newline="\n") as out:
            print(FORMAT, CONVENTION, file=out, sep="\n")
            np.savetxt(out, mixture[None, :], fmt="%.17g")
            print("25 255", file=out)
            np.savetxt(out, np.column_stack((data, operator)), fmt="%.17g")
    except (OSError, ValueError, AssertionError, np.linalg.LinAlgError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
