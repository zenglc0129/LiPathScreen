"""Offline check of the T1 development-grid comparison. Run from the package root.

    python -B scripts/grid_check.py

Reads evidence/dev_profiles.csv, dev_grid.csv and dev_grid.json. Writes no files.
"""

from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import re
from statistics import median


MODELS = ("mp", "omat", "chgnet")
MASKS = {"B5_01356": (0, 1, 3, 5, 6), "B5_02346": (0, 2, 3, 4, 6)}
BANDS = ("A", "B7", *MASKS)
TOL = 1e-12


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def compare(got, expected, field):
    if isinstance(got, dict):
        require(isinstance(expected, dict) and got.keys() == expected.keys(), f"{field}: keys")
        for key, value in got.items():
            compare(value, expected[key], f"{field}/{key}")
    elif isinstance(got, int):
        require(got == expected, f"{field}: observed {got}, expected {expected}")
    else:
        require(math.isclose(got, expected, rel_tol=0., abs_tol=TOL),
                f"{field}: observed {got}, expected {expected}")


def profiles(path):
    matrix = defaultdict(dict)
    for row in read_csv(path):
        band = row["band"]
        if band == "IDPP":
            continue
        event, model = row["event_id"], row["model"]
        n, image = int(row["n"]), int(row["image"])
        require(re.fullmatch(r"[0-9a-f]{64}", event) and band in ("A", "B")
                and (model in MODELS or (band, model) == ("A", "dft")), "image key")
        require(n in ((5, 7) if band == "A" else (7,)) and 0 <= image < n, "image range")
        key = band, model
        curve = matrix[event].setdefault(key, [None] * n)
        value = float(row["energy_eV"])
        require(len(curve) == n and curve[image] is None and math.isfinite(value), "curve data")
        curve[image] = value
    keys = {(b, m) for b in ("A", "B") for m in MODELS} | {("A", "dft")}
    require(len(matrix) == 168, "paired event coverage")
    for curves in matrix.values():
        require(curves.keys() == keys, "missing band or method")
        for (band, model), curve in curves.items():
            require(None not in curve and curve[0] == 0.0 and
                    (band != "A" or len(curve) == len(curves["A", "dft"])), "incomplete relative curve")
    return matrix


def recover(curves):
    na = len(curves["A", "dft"])
    y = max(curves["A", "dft"]) - curves["A", "dft"][0]
    result = {"nA": na, "nB": 7, "y_eV": y}
    masks = {"A": range(na), "B7": range(7), **MASKS}
    for key, indices in masks.items():
        band = "A" if key == "A" else "B"
        barriers = []
        for model in MODELS:
            profile = curves[band, model]
            barriers.append(max(profile[i] for i in indices) - profile[0])
        q = median(barriers)
        error = q - y
        result.update({f"q_{key}_eV": q, f"error_{key}_eV": error,
                       f"abs_error_{key}_eV": abs(error), f"Z_{key}": int(abs(error) >= 0.15-TOL)})
    for key in MASKS:
        drop = result["q_B7_eV"] - result[f"q_{key}_eV"]
        require(drop >= 0, "a nested grid exceeded the full-grid barrier")
        result[f"B7_minus_{key}_eV"] = drop
    result["abs_B7_minus_A_eV"] = abs(result["q_B7_eV"] - result["q_A_eV"])
    return result


def describe(values):
    values = sorted(values)
    n = len(values)
    j, r = divmod(9*(n-1), 10)
    q90 = values[j] if r == 0 else values[j] + (values[j+1]-values[j])*r/10
    return {"mean": math.fsum(values)/n, "median": median(values), "p90": q90, "max": values[-1]}


def summarize(records):
    n = len(records)
    output = {"events": n, "groups": len({r["group"] for r in records}), "estimators": {},
              "B7_minus_nested5_eV": {}, "absolute_B7_minus_A_eV": describe(r["abs_B7_minus_A_eV"] for r in records)}
    for key in BANDS:
        failures = sum(r[f"Z_{key}"] for r in records)
        output["estimators"][key] = {
            "signed_error_eV": describe(r[f"error_{key}_eV"] for r in records),
            "absolute_error_eV": describe(r[f"abs_error_{key}_eV"] for r in records),
            "risk": {"large_errors": failures, "denominator": n, "fraction": failures/n},
        }
    for key in MASKS:
        reductions = [r[f"B7_minus_{key}_eV"] for r in records]
        output["B7_minus_nested5_eV"][key] = {
            **describe(reductions), "strictly_positive": sum(x > 0 for x in reductions),
            "above_1e_minus_12_eV": sum(x > TOL for x in reductions), "denominator": n,
        }
    return output


def check(root=Path(".")):
    directory = Path(root) / "evidence"
    curves = profiles(directory / "dev_profiles.csv")
    reference = json.loads((directory / "dev_grid.json").read_text(encoding="utf-8"))
    require(reference["definitions"]["subsets_zero_based"] == {k: list(v) for k,v in MASKS.items()},
            "nested-grid specification")
    records = []
    for row in read_csv(directory / "dev_grid.csv"):
        event, group = row["event_sha256"], row["dev_group"]
        require(event in curves and re.fullmatch(r"D\d{3}", group), "unpaired event or group")
        rebuilt = recover(curves.pop(event))
        require(set(row) == set(rebuilt) | {"event_sha256", "dev_group"}, "row schema")
        for field, value in rebuilt.items():
            compare(value, float(row[field]), f"event {event}/{field}")
        records.append({**rebuilt, "group": group})
    require(not curves and {r["group"] for r in records} == {f"D{i:03d}" for i in range(1,60)}, "membership")
    strata = {"all": summarize(records)}
    for n in (5, 7):
        strata[f"A{n}"] = summarize([r for r in records if r["nA"] == n])
    compare(strata, reference["strata"], "strata")
    return strata


if __name__ == "__main__":
    for name, stratum in check().items():
        print(f"PASS {name}: {stratum['events']} events, {stratum['groups']} hosts; "
              "A, B7 and both nested B5 grids reproduced.")
