#!/usr/bin/env python3
"""Collect durable DDScan point records, including an interrupted scan."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path


def unique_fields(pairs: list[tuple[str, object]]) -> dict:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate JSON fields")
    return result


def read(path: Path) -> dict:
    return json.loads(path.read_text(), object_pairs_hook=unique_fields)


def numeric(value: object) -> float:
    if type(value) in (int, float) and math.isfinite(value):
        return float(value)
    if isinstance(value, str) and value in ("nan", "inf", "-inf"):
        return float(value)
    raise ValueError(f"invalid row value: {value!r}")


def collect(journal: Path, out: Path) -> dict:
    """Validate records before writing sorted tables to a fresh directory."""
    meta = read(journal / "scan.json")
    per = meta["rows_per_group"]
    columns = meta["profile_columns"].split()
    coords = meta["coordinates"]
    groups = meta["groups"]
    identity = meta["identity"]
    if (meta["schema_version"] != 1 or type(per) is not int or per <= 0
            or len(columns) != 29 or columns[:2] != ["R", "mu"] or len(coords) != per
            or not groups or meta["row_size"] < 30 or len(identity) not in (32, 64)
            or any(c not in "0123456789abcdef" for c in identity)):
        raise ValueError("invalid scan journal metadata")
    for coordinate in coords:
        if len(coordinate) != 2 or not all(math.isfinite(numeric(v)) and numeric(v) > 0 for v in coordinate):
            raise ValueError("invalid grid coordinate")
    names = [(g["ordering"], g["case"], g["dataset"]) for g in groups]
    if len(set(names)) != len(names) or any(
        o not in ("NO", "IO") or c not in ("massless", "half-mass", "all-mass")
        or d not in ("juno", "tao", "joint") for o, c, d in names
    ):
        raise ValueError("invalid or duplicate group")
    expected_dirs = {str(i) for i in range(len(groups))}
    if {p.name for p in journal.iterdir() if p.is_dir()} != expected_dirs:
        raise ValueError("unexpected group directories")
    recovered: dict[int, dict] = {}
    for group_id in range(len(groups)):
        for path in (journal / str(group_id)).glob("*.json"):
            shard = read(path)
            task = shard["task"]
            if (shard["identity"] != identity or type(task) is not int or task < 0
                    or task // per != group_id or task in recovered or path.name != f"{task}.json"
                    or shard["local_task"] != task % per or len(shard["row"]) != meta["row_size"]):
                raise ValueError(f"inconsistent point shard: {path}")
            values = list(map(numeric, shard["row"]))
            if (values[0] != task or values[1:3] != coords[task % per]
                    or values[7] != groups[group_id]["chi2_standard"]):
                raise ValueError(f"point coordinate or baseline mismatch: {path}")
            recovered[task] = shard
    timeout_path = journal / "timeout.json"
    timeout = read(timeout_path) if timeout_path.is_file() else None
    if timeout is not None and (timeout["identity"] != identity or timeout["committed"] != len(recovered)):
        raise ValueError("timeout record does not match committed points")

    out.mkdir(parents=True, exist_ok=False)
    counts = []
    with (out / "missing.tsv").open("w") as missing:
        missing.write("task\tgroup_id\tordering\tcase\tdataset\tlocal_task\tR_um\tmu_eV\n")
        for group_id, (ordering, case, dataset) in enumerate(names):
            path = out / ordering / case / dataset
            path.mkdir(parents=True)
            ids = range(group_id * per, (group_id + 1) * per)
            count = sum(i in recovered for i in ids)
            counts.append({"ordering": ordering, "case": case, "dataset": dataset,
                           "received": count, "expected": per})
            name = f"profile_{case}.dat" if count == per else f"profile_{case}.partial.tsv"
            with (path / name).open("w") as profile, (path / "points.jsonl").open("w") as raw:
                profile.write(f"# schema_version=3 numeric_columns=29 ordering={ordering} dataset={dataset}\n")
                profile.write(f"# recovered_points={count} expected_points={per}\n")
                profile.write("# columns: " + " ".join(columns) + "\n")
                for task in ids:
                    local = task % per
                    if task not in recovered:
                        r, mu = coords[local]
                        missing.write(f"{task}\t{group_id}\t{ordering}\t{case}\t{dataset}\t{local}\t{r}\t{mu}\n")
                        continue
                    shard = recovered[task]
                    profile.write(" ".join(f"{numeric(v):.10e}" for v in shard["row"][1:30]) + "\n")
                    raw.write(json.dumps(shard, allow_nan=False) + "\n")
    expected = len(groups) * per
    summary = {"identity": identity, "committed": len(recovered), "expected": expected,
               "grid_complete": len(recovered) == expected, "timeout": timeout, "groups": counts}
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("journal", type=Path, help="scanner's profile.points directory")
    parser.add_argument("--out", type=Path, required=True, help="fresh output directory")
    args = parser.parse_args()
    try:
        summary = collect(args.journal, args.out)
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(2, f"collect_ddscan_points: {error}\n")
    print(f"Collected {summary['committed']}/{summary['expected']} points; see {args.out / 'missing.tsv'}")


if __name__ == "__main__":
    main()
