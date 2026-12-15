"""Independent T1 audit. Run from the R50 project or release root.

Read only the paired scalar CSV and the matched-subset JSON. Recreate the
bootstrap denominator support, not the percentile endpoints. No row data are
printed, and no files are written.
"""
import csv
import json
import math
from pathlib import Path
import re

import numpy as np


CSV_NAME = "test_362_anonymized_paired_scalars.csv"
FLAGS = ("oxide", "u_proxy", "endpoint", "winding")
BANDS = ("A", "B")
MODELS = ("mp", "omat", "chgnet")
HEADER = ("event_id", "host", "nA", *FLAGS,
          *(f"{t}_{m}" for t in BANDS for m in MODELS), "y")
EPS = 1e-12
DRAWS = 5000
SEED = 491215


def require(ok, label):
    if not ok:
        raise ValueError(f"T1 check failed: {label}")


def unique_object(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "duplicate JSON field")
    return obj


def number(x):
    return type(x) in (float, int) and math.isfinite(x)


def equal(value, target, label):
    if target is None:
        require(value is None, label)
    else:
        require(number(value) and abs(value - target) < EPS, label)


def counts(actual, expected, key):
    for field, n in expected.items():
        require(type(actual[field]) is int and actual[field] == n, f"{key}.{field}")


def scalar_rows(path):
    rows = []
    seen = set()
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        require(tuple(reader.fieldnames or ()) == HEADER, "CSV header")
        for row in reader:
            require(None not in row and None not in row.values(), "CSV row width")
            token = row["event_id"]
            require(re.fullmatch("[0-9a-f]{64}", token) and token not in seen, "event keys")
            seen.add(token)
            require(row["nA"] in ("5", "7"), "image stratum")
            require(all(row[k] in ("0", "1") for k in FLAGS), "binary flags")
            try:
                values = [float(row[k]) for k in HEADER[-7:]]
            except ValueError:
                raise ValueError("T1 check failed: malformed scalar") from None
            require(all(map(math.isfinite, values)), "nonfinite prediction or reference")
            for start, t in ((0, "A"), (3, "B")):
                bottom, middle, top = sorted(values[start:start + 3])
                spread = top - bottom
                error = abs(middle - values[-1])
                require(math.isfinite(spread) and math.isfinite(error), "nonfinite derived value")
                row[t] = (spread, spread <= 0.10 + EPS, int(error >= 0.15 - EPS))
            rows.append(row)
    require(len(rows) == 362, "event count")
    require({r["host"] for r in rows} == {f"G{i:03}" for i in range(1, 120)}, "host codes")
    return rows


def hosts(rows):
    return {r["host"] for r in rows}


def ratio(n, d):
    return n / d if d else None


def difference(x, y):
    return None if x is None or y is None else x - y


def check():
    """Raise on a mismatch, otherwise return a JSON-compatible aggregate receipt."""
    path = Path("data") / CSV_NAME
    if not path.exists():
        path = Path("work/staging") / CSV_NAME
    rows = scalar_rows(path)
    with Path("evidence/matched_7img_stats.json").open(encoding="utf-8-sig") as stream:
        stats = json.load(stream, object_pairs_hook=unique_object)

    strata = {"all": rows, **{n: [r for r in rows if r["nA"] == n] for n in ("5", "7")}}
    for key, sample in strata.items():
        expected = {f: sum(r[f] == "1" for r in sample) for f in FLAGS}
        expected.update(n=len(sample), hosts=len(hosts(sample)),
                        either=sum("1" in (r["endpoint"], r["winding"]) for r in sample))
        counts(stats["composition"][key], expected, "composition." + key)
    matched = strata["7"]
    n = len(matched)
    require(n == 85 and len(strata["5"]) == 277, "5/7-image denominators")
    k = (n + 4) // 5  # ceil(20% of n)
    require(k == 17, "matched selection size")

    # A denominator exists iff the draw contains at least one host contributing
    # a member. Multiplicity changes the estimate but cannot change that test.
    codes = sorted(hosts(matched))
    draws = np.random.default_rng(SEED).integers(len(codes), size=(DRAWS, len(codes)))
    complete = np.ones(DRAWS, dtype=bool)

    def support(sample):
        present = hosts(sample)
        return np.array([h in present for h in codes], dtype=bool)[draws].any(axis=1)

    points = {}
    masks = {}

    def record(name, point, mask):
        points[name] = point
        masks[name] = mask

    for t in BANDS:
        low = [r for r in matched if r[t][1]]
        high = [r for r in matched if not r[t][1]]
        # The released identifier already is the SHA-256 tie key.
        kept = sorted(matched, key=lambda r: (r[t][0], r["event_id"]))[:k]
        risks = {}
        for arm, sample in (("all", matched), ("low", low), ("higher", high), ("kept", kept)):
            z = sum(r[t][2] for r in sample)
            counts(stats["arms"][t][arm], dict(n=len(sample), hosts=len(hosts(sample)), z=z),
                   f"arms.{t}.{arm}")
            risks[arm] = ratio(z, len(sample))
        valid_low, valid_high = support(low), support(high)
        record(t + ".R", risks["all"], complete)
        record(t + ".L", risks["low"], valid_low)
        record(t + ".H", risks["higher"], valid_high)
        record(t + ".coverage", len(low) / n, complete)
        record(t + ".D", difference(risks["low"], risks["higher"]), valid_low & valid_high)
        record(t + ".K", risks["kept"], complete)
        record(t + ".G", risks["kept"] - risks["all"], complete)

    for key in ("R", "L", "H", "coverage", "D", "K", "G"):
        left, right = "A." + key, "B." + key
        record("delta." + key, difference(points[right], points[left]), masks[left] & masks[right])

    both = [r for r in matched if r["A"][1] and r["B"][1]]
    for tag, sample in (("all", matched), ("both_low", both)):
        cells = dict.fromkeys(("00", "01", "10", "11"), 0)
        for r in sample:
            cells[str(r["A"][2]) + str(r["B"][2])] += 1
        size = len(sample)
        counts(stats["paired"][tag], dict(n=size, hosts=len(hosts(sample)), **cells),
               "paired." + tag)
        valid = support(sample)
        for key, count in cells.items():
            record(tag + ".p" + key, ratio(count, size), valid)
        record(tag + ".A", ratio(cells["10"] + cells["11"], size), valid)
        record(tag + ".B", ratio(cells["01"] + cells["11"], size), valid)
        record(tag + ".delta", ratio(cells["01"] - cells["10"], size), valid)

    metrics = stats["metrics"]
    require(set(metrics) == set(points), "metric inventory")
    valid_counts = {}
    for key, point in points.items():
        entry = metrics[key]
        equal(entry["estimate"], point, key + ".estimate")
        valid = int(masks[key].sum())
        valid_counts[key] = valid
        counts(entry, dict(valid=valid, invalid=DRAWS - valid), key)
        lo, hi = entry["lo"], entry["hi"]
        if valid:
            require(number(lo) and number(hi) and lo <= hi, key + ".interval")
        else:
            require(lo is None and hi is None, key + ".undefined interval")

    # Cross-check identities on the reported numbers as well as the raw counts.
    def est(key):
        return metrics[key]["estimate"]

    for t in (*BANDS, "delta"):
        equal(est(t + ".K"), est(t + ".R") + est(t + ".G"), t + ".K=R+G")
        equal(est(t + ".D"), difference(est(t + ".L"), est(t + ".H")), t + ".D=L-H")
        equal(est("all." + t), est(t + ".R"), t + ".paired risk")
    for tag in ("all", "both_low"):
        equal(est(tag + ".delta"), difference(est(tag + ".B"), est(tag + ".A")),
              tag + ".paired difference")
        if est(tag + ".A") is not None:
            equal(sum(est(tag + ".p" + c) for c in ("00", "01", "10", "11")),
                  1.0, tag + ".cell sum")
            equal(est(tag + ".delta"), est(tag + ".p01") - est(tag + ".p10"),
                  tag + ".discordance")
    return dict(status="PASS", events=len(rows), matched=n, hosts=len(codes), kept=k,
                both_low=len(both), metrics=len(points), draws=DRAWS, seed=SEED,
                valid_draws=valid_counts, interval_endpoints_recomputed=False)


if __name__ == "__main__":
    result = check()
    from identity import check as check_full
    from matched import analyze
    from identity import scalars
    out=check_full()
    require(analyze(scalars())==json.loads(Path('evidence/matched_7img_stats.json').read_bytes()),'recomputed interval endpoints')
    print('PASS T2 | 724 triplets, full and matched integer and risk identities, bootstrap percentiles reproduced')
    print('Max full error',out['retention_identity_max_residual'])
    print("PASS T1 | {events} events | {matched} matched in {hosts} hosts | "
          "{kept} retained per band | {both_low} both low | {metrics} estimates | "
          "{draws} draw support checks per estimate".format(**result))
