"""Verify Table I, Tables S1 and S9, and original gates from public aggregate records."""
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import fmean, stdev


def check(value, message):
    if not value:
        raise ValueError(message)


def close(a, b, message):
    check(math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-12), message)


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def s1(doc):
    cohort = doc["cohort"]
    fit = cohort["fit"]
    result = {}
    for split, registered in cohort["registered"].items():
        a, b = (cohort["complete_profile_triplets"][split][t] for t in "AB")
        events, hosts = registered["paths"], registered["groups"]
        if split == "train":
            check(a == b == fit["fitted_paths"] == events-1 and hosts == fit["as_released"] and
                  fit["fitted_groups"] == hosts-1, "Training failure accounting")
            usable = fit["fitted_groups"]
        else:
            check(a == b == events, "Incomplete nontraining cohort")
            usable = hosts
        result[split] = dict(events=events, hosts=hosts, A_complete=a, B_complete=b, usable_hosts=usable)
    check(sum(s["events"] for s in result.values()) == cohort["count_events"] == 1681 and
          sum(s["hosts"] for s in result.values()) == cohort["count_hosts"] == 594,
          "S1 partition totals")
    return result


def table_i(folder, doc):
    archive = doc["table_I"]
    grid = {(r["track"],r["metric"]):r for r in rows(folder/"threshold_sensitivity.csv") if
            r["weight"] == "event" and float(r["spread_cutoff_eV"]) == .10 and float(r["error_cutoff_eV"]) == .15}
    observed = {(r["track"], r["arm"], r["metric"]):r for r in rows(folder / "risk_summary.csv")
                if r["weight"] == "event" and r["population"] == "all" and r["arm"] in ("all","low","higher")}
    result = {}
    for r in archive["median_predictor"]:
        track, arm = r["track"], r["population"]
        v = observed[track, arm, "Z_risk"]
        n, h, z, u, o = (int(v[k]) for k in ("events", "hosts", "z", "u", "o"))
        check(n == int(r["paths"]) and h == int(r["groups"]), "Table I denoms")
        close(z/n, float(r["fraction_ge_0p15"]), "Table I severe error fraction")
        for metric, count in (("Z_risk",z), ("U_risk",u), ("O_risk",o)):
            close(float(observed[track, arm, metric]["estimate"]), count/n, "Table I numerators")
        low, high = float(v["ci_low"]), float(v["ci_high"])
        if arm in ("low","higher"):
            independent = grid[track, arm+"_Z_risk"]
            for col in ("estimate","ci_low","ci_high"):
                close(float(v[col]), float(independent[col]), "Table I / threshold table cross-check")
            check(n == int(independent[arm+"_events"]) and h == int(independent[arm+"_hosts"]) and
                  z == int(independent[arm+"_Z"]), "Table I / threshold numerators")
        check(0 <= low <= z/n <= high <= 1 and int(v["valid_draws"]) == 5000 and int(v["invalid_draws"]) == 0,
              "Table I bootstrap metadata")
        result[track+"_"+arm] = dict(events=n, hosts=h, Z=z, U=u, O=o, risk=z/n, host_bootstrap_95=[low, high])
    check(len(result) == 6, "Table I coverage")
    for track, old in archive["conditional_signed"].items():
        low = result[track+"_low"]
        check((low["events"],low["hosts"],low["U"],low["O"]) == (old["n"],old["groups"],old["under_n"],old["over_n"]),
              "Table I original common-sign audit")
        for k in ("events","Z","U","O"):
            check(result[track+"_all"][k] == low[k]+result[track+"_higher"][k], "Nonadditive event count")
    return result


def h1(doc, support):
    facts, training = doc["h1"]["conditional_test"], doc["h1"]["train_test_brier"]
    v = {(r["track"],r["split"],r["condition"]):(int(r["paths"]),int(r["groups"])) for r in support}
    check(v["B","test","low_U"] == (facts["positive"],facts["positive_groups"]) and
          v["B","test","low_non_U"] == (facts["negative"],facts["negative_groups"]), "H1 support differs")
    rules = doc["registration"]["minimum"]
    supported = all(facts[x] >= rules["low_spread_"+r] for x,r in
                    (("positive","positive_paths"),("negative","negative_paths"),
                     ("positive_groups","positive_groups"),("negative_groups","negative_groups")))
    check(supported == facts["supported"] == False and facts["auroc"] is None and facts["ap"] is None,
          "H1 underpowered ranking")
    baseline = training["forecasts"]["training_prevalence"]
    n, g = v["B","train","low"]
    positives = v["B","train","low_U"][0]
    p = positives/n
    check((positive_count := facts["positive"]) + facts["negative"] == facts["n"] and
          (n,positives) == (baseline["n"], baseline["pos"]), "H1 prevalence denominators")
    brier = (positive_count*(1-p)**2 + facts["negative"]*p*p)/facts["n"]
    close(brier, baseline["brier"], "Training-prevalence Brier")
    return dict(state="INCONCLUSIVE", positive=positive_count, positive_hosts=facts["positive_groups"],
                negatives=facts["negative"], negative_hosts=facts["negative_groups"], train_events=n, train_hosts=g,
                train_positive=positives, train_prevalence_brier=brier)


def h2(doc):
    r = doc["h2"]["check"]
    base, candidate = r["base"], r["candidate"]
    rules = doc["registration"]["targets"]
    gain = base["mae_eV"]-candidate["mae_eV"]
    close(gain, r["baseline_minus_candidate_mae_eV"], "H2 paired point difference")
    close(gain/base["mae_eV"], r["relative_mae_gain"], "H2 relative MAE")
    point = doc["h2"]["point_by_track"]["B"]
    close(base["mae_eV"], point["selected_control_mae"], "H2 control point MAE")
    close(candidate["mae_eV"], point["candidate_mae"], "H2 candidate MAE")
    ci = r["paired_mae_gain_ci"]
    check(ci["low"] <= gain <= ci["high"] < 0 and r["relative_mae_gain"] < rules["relative_mae_reduction"],
          "H2 point criterion")
    k = math.ceil(rules["min_coverage"]*r["paths"])
    best = max(0,k-r["true_qualified"])/k
    fac = 1-rules["relative_false_discovery_reduction"]
    registered = fac*base["false"]/base["accepted"]
    equal_size = fac*base["k_false"]/k
    close(registered, r["registered_ceiling"], "H2 registered ceiling")
    close(equal_size, r["same_k_ceiling"], "H2 matched shortlist ceiling")
    close(best, r["oracle_floor"], "H2 oracle floor")
    check(k == r["k"] and best > registered and best <= equal_size and
          candidate["k_false"]/k > equal_size and candidate["accepted"] < k and
          math.floor(k*equal_size) == r["equal_k_required_at_most_false"], "H2 FDR feasibility")
    for threshold, row in doc["h2"]["registered_thresholds"].items():
        floor = max(0,k-row["known_true_among_common"])/k
        close(floor, row["best_possible_paired_fdr"], "Threshold sensitivity oracle")
        for m in ("baseline","candidate"):
            a = row[m]
            close(a["false_discoveries"]/a["accepted"], a["fdr"], "Threshold FDR")
            close(a["accepted"]/row["n"], a["coverage"], "Threshold coverage")
        close(fac*row["baseline"]["fdr"], row["gate_fdr_ceiling"], "Threshold-specific FDR ceiling")
    return dict(point="FAIL", screening="FAIL", selected_control=point["selected_control"],
                baseline_minus_candidate_mae_eV=gain, historical_paired_ci=ci,
                minimum_shortlist=k, oracle_floor=best, threshold_ceiling=registered, equal_size_ceiling=equal_size)


def calibration(doc):
    a = doc["calibration"]
    rank = math.ceil((a["enrolled"]["groups"]+1)*a["target"])
    check(rank == a["rank"] == 55 and a["stored_individual_calibration_scores"] is False, "Calibration rank/availability")
    result = {}
    for m, r in a["B"].items():
        p, g = r["paths"]/r["of_paths"], r["groups"]/r["of_groups"]
        checks = r["evaluation"]
        close(p, r["path_coverage"], "Path coverage")
        close(g, r["group_coverage"], "Group coverage")
        close(p, checks["path_coverage"], "Original path coverage")
        close(g, checks["simultaneous_coverage"], "Original host coverage")
        close(r["mean_width_eV"], checks["mean_width"], "Mean interval width")
        close(r["median_width_eV"], checks["median_width"], "Median interval width")
        decision = "PASS" if g >= a["target"] else "FAIL"
        check(decision == checks["coverage_gate"], "Interval decision")
        result[m] = dict(group_coverage=g, path_coverage=p, mean_width_eV=r["mean_width_eV"],
                         historical_radius_eV=r["radius_eV"], historical_group_ci=r["group_coverage_ci"], state=decision)
    check(result["M1_calibrated"]["state"] == "FAIL" and result["B4_split"]["state"] == "PASS",
          "Ordinary and candidate interval outcomes")
    return dict(calibration_groups=a["enrolled"]["groups"], rank=rank, B=result)


def s9(doc, seed_rows):
    r = doc["replay"]
    budgets, seeds = r["budgets"], r["seeds"]
    policy = doc["registration"]["replay"]
    check(budgets == policy["completed_path_budgets"] and seeds == policy["seeds"] and len(budgets) == 3 and
          r["initial"] == policy["initial_paths"] and r["round"] == policy["round_size"], "Replay protocol")
    a,b,c = budgets
    weights = [(b-a)/(2*(c-a)), .5, (c-b)/(2*(c-a))]
    for measured, saved in zip(weights, r["area_weights"], strict=True):
        close(measured, saved, "Trapezoidal weights")
    values = {}
    for row in seed_rows:
        key = row["strategy"], int(row["seed"]), int(row["budget"])
        check(key not in values and int(row["paths"]) == r["common_events"] and int(row["groups"]) == r["groups"],
              "Invalid replay evaluation")
        values[key] = float(row["mae_eV"])
    strategies = policy["methods"]
    check(len(seeds)*len(budgets)*len(strategies) == len(values) == 60 and
          r["pairs"] == len(seeds)*len(strategies) and (c-r["initial"])/r["round"]+1 == r["batches_per_pair"],
          "Replay enrollment and batch counts")
    table = {}
    for m in strategies:
        saved = r["strategies"][m]
        average = [fmean(values[m,s,budget] for s in seeds) for budget in budgets]
        areas = [sum(values[m,s,budget]*w for w,budget in zip(weights,budgets)) for s in seeds]
        for mean,budget in zip(average,budgets):
            close(mean, saved["observed_budget_mae_eV"][str(budget)], "S9 budget mean")
        for value,seed in zip(areas,seeds):
            close(value, saved["area_by_seed_eV"][str(seed)], "S9 per-seed area")
        close(fmean(areas), saved["area_mean_eV"], "S9 area")
        close(stdev(areas), saved["sample_sd_across_seeds_eV"], "S9 between-seed dispersion")
        table[m] = dict(budget_means_eV=average, area_eV=fmean(areas), seed_sample_sd_eV=stdev(areas))
    diffs = []
    for m in strategies:
        if m=="candidate":
            continue
        fixed = table[m]["area_eV"]-table["candidate"]["area_eV"]
        hist = r["strategies"][m]
        close(fixed, hist["fixed_control_minus_candidate_eV"], "H3 fixed-control contrast")
        ci = hist["fixed_control_ci"]
        check(ci["low"] <= fixed <= ci["high"] and ci["low"] <= 0 <= ci["high"], "H3 named-control interval")
        table[m]["archived_fixed_control_minus_candidate_ci"] = ci
        diffs.append(fixed)
    best = min(diffs)
    close(best, r["strongest_minus_candidate_eV"], "H3 best control minus candidate area")
    interval = r["minimum_control_in_each_draw_ci"]
    check(interval["low"] <= best <= interval["high"] < 0 and best < 0 and r["gate"] == "FAIL",
          "Registered replay failure")
    return dict(table=table, weights=weights, best_control_minus_candidate_eV=best,
                historical_minimum_control_within_draw_ci=interval, history_count=r["pairs"],
                terminal_budget_charges=r["pairs"]*c, state="FAIL")


def verify(root=None):
    root = Path(root) if root else Path(__file__).resolve().parents[1]
    ev = root / "evidence"
    hist = ev / "history"
    pins = json.loads((hist/"provenance.json").read_bytes())["exports_sha256"]
    check(set(pins) == {"historical_outcomes.json","agreement_support.csv","replay_seeds.csv"}, "Historical input set")
    for name, digest in pins.items():
        check(hashlib.sha256((hist/name).read_bytes()).hexdigest()==digest, "Historical aggregate checksum")
    d = json.loads((hist/"historical_outcomes.json").read_bytes())
    checks = dict(S1=s1(d), table_I=table_i(ev,d), H1=h1(d,rows(hist/"agreement_support.csv")),
                  H2=h2(d), calibration=calibration(d), S9=s9(d,rows(hist/"replay_seeds.csv")))
    expected = dict(H1_primary_common_risk=checks["H1"]["state"], H2_point=checks["H2"]["point"],
                    H2_screening=checks["H2"]["screening"], interval=checks["calibration"]["B"]["M1_calibrated"]["state"],
                    H3_replay=checks["S9"]["state"])
    check(expected == d["decisions"], "Original registered decisions")
    return dict(status="PASS", **checks)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, allow_nan=False))
