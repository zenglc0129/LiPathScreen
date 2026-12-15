"""Offline replay of the five R49 aggregate tables from released scalar data.

Usage: python scripts/replay_risks.py [--data CSV] [--evidence-dir DIR]
Optional --output-dir writes the recomputed CSV tables to a separate directory.
The estimator and resampling functions below are from the R49 analysis. Input
event IDs are already SHA-256 tie keys; host labels preserve original order.
"""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re

# Small matrix-vector products run more consistently with a bounded BLAS pool.
for knob in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(knob, "2")
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BASENAME = "test_362_anonymized_paired_scalars.csv"
TABLES = ("risk_summary", "paired_path_summary", "risk_coverage", "threshold_sensitivity", "risk_strata")
WEIGHTS = ("event", "equal_host")
MODELS = ("mp", "omat", "chgnet")
TRACKS = ("A", "B")
EPS = 1e-12
ATOL = 1e-11
FIELDS = ("event_id", "host", "nA", "oxide", "u_proxy", "endpoint", "winding",
          "A_mp", "A_omat", "A_chgnet", "B_mp", "B_omat", "B_chgnet", "y")
STAT_FIELDS = ("estimate", "ci_low", "ci_high")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def draws(group,seed,n):
    names,ix,counts=np.unique(group,return_inverse=True,return_counts=True)
    rng=np.random.default_rng(seed)
    pick=rng.integers(len(names),size=(n,len(names)))
    freq=np.zeros((n+1,len(names)),dtype=np.int16)
    freq[0]=1
    np.add.at(freq,(np.arange(1,n+1)[:,None],pick),1)
    return freq[:,ix],counts[ix]

def divide(num,den):
    return np.divide(num,den,out=np.full(np.broadcast_shapes(np.shape(num),np.shape(den)),np.nan),where=np.asarray(den)>0)

def interval(estimate):
    arr=np.asarray(estimate,dtype=float)
    valid=np.isfinite(arr[1:])
    ci=np.quantile(arr[1:][valid],[.025,.975]) if valid.any() else [None,None]
    return dict(estimate=float(arr[0]) if np.isfinite(arr[0]) else None,ci_low=ci[0],ci_high=ci[1],
                valid_draws=int(valid.sum()),invalid_draws=int((~valid).sum()))

def average(w,x,mask):
    if not mask.any():
        return np.full(len(w),np.nan)
    return divide(w@(np.where(mask,x,0.)),w@mask.astype(float))

def pct(x,w,mask,probs,balanced):
    """Integer multiplicities use NumPy linear percentiles, fractional weights inverse empirical CDF."""
    out=np.full((len(probs),len(w)),np.nan)
    if not mask.any():
        return out
    rank=np.flatnonzero(mask)[np.argsort(x[mask],kind="stable")]
    bw=w[:,rank]
    cumulative=np.cumsum(bw,axis=1)
    nonempty=cumulative[:,-1]>0
    c=cumulative[nonempty]; totals=c[:,-1]
    for j,p in enumerate(probs):
        if balanced:
            k=(c < (p*totals)[:,None]-1e-14).sum(axis=1)
            out[j,nonempty]=x[rank[k]]
        else:
            pos=p*(totals-1)
            lo=np.floor(pos); hi=np.ceil(pos)
            a=x[rank[(c<=lo[:,None]).sum(axis=1)]]
            b=x[rank[(c<=hi[:,None]).sum(axis=1)]]
            out[j,nonempty]=a+(pos-lo)*(b-a)
    return out

def group_n(g,mask):
    return len(np.unique(g[mask]))

def base(pop,t,wt,arm,mask,g,z,u,o):
    return dict(population=pop,track=t,weight=wt,arm=arm,events=int(mask.sum()),hosts=group_n(g,mask),
                z=int(np.count_nonzero(mask&z)),u=int(np.count_nonzero(mask&u)),o=int(np.count_nonzero(mask&o)))

def add(table,meta,metric,arr):
    table.append(dict(**meta,metric=metric,**interval(arr)))

def arm_table(table,f,t,wt,w,g,pop,e,full):
    z,u,o,L=(f[k] for k in ("Z","U","O","L"))
    rs={}
    admitted=w@e.astype(float)
    low=e&L; high=e&~L
    for arm,mask in (("all",e),("low",low),("higher",high)):
        meta=base(pop,t,wt,arm,mask,g,z,u,o)
        meta.update(low_events=int(low.sum()),higher_events=int(high.sum()),low_hosts=group_n(g,low),
                    higher_hosts=group_n(g,high),support="exploratory_lt10_hosts" if meta["hosts"]<10 else "descriptive")
        msum=w@mask.astype(float)
        risk=average(w,z,mask)
        rs[arm]=risk
        add(table,meta,"Z_risk",risk)
        add(table,meta,"coverage",divide(msum,admitted))
        add(table,meta,"rejection",1-divide(msum,admitted))
        if meta["hosts"]>=3 and meta["events"]>=5:
            add(table,meta,"mean_signed_error_eV",average(w,f["err"],mask))
            add(table,meta,"mean_absolute_error_eV",average(w,f["a"],mask))
            if full and meta["hosts"]>=10:
                for alpha,q in zip(("median","p90","p95"),pct(f["a"],w,mask,[.50,.90,.95],wt=="equal_host")):
                    add(table,meta,alpha+"_absolute_error_eV",q)
        if full:
            add(table,meta,"U_risk",average(w,u,mask))
            add(table,meta,"O_risk",average(w,o,mask))
    meta=base(pop,t,wt,"low_vs_higher",e,g,z,u,o)
    meta.update(low_events=int(low.sum()),higher_events=int(high.sum()),low_hosts=group_n(g,low),
                higher_hosts=group_n(g,high),support="exploratory_lt10_hosts_per_arm" if min(group_n(g,low),group_n(g,high))<10 else "descriptive")
    add(table,meta,"D_low_minus_higher",rs["low"]-rs["higher"])
    add(table,meta,"relative_risk_low_over_higher",divide(rs["low"],rs["higher"]))
    return rs["low"]-rs["higher"]

def paired_table(table,frame,g,wt,w,allpaths,contrast):
    a,b=frame["A"],frame["B"]
    masks={"all":allpaths,"both_low":a["L"]&b["L"],"only_A_low":a["L"]&~b["L"],
           "only_B_low":~a["L"]&b["L"],"neither_low":~a["L"]&~b["L"]}
    for pop,e in masks.items():
        n=int(e.sum()); ng=group_n(g,e)
        meta=dict(population=pop,weight=wt,events=n,hosts=ng,A_Z=int((e&a["Z"]).sum()),B_Z=int((e&b["Z"]).sum()),
                  support="exploratory_lt10_hosts" if ng<10 else "descriptive",cell_count=None,cell_hosts=None)
        for t,f in frame.items():
            add(table,meta,t+"_Z_risk",average(w,f["Z"],e))
            add(table,meta,t+"_coverage",average(w,f["L"],e))
            if ng>=3 and n>=5:
                add(table,meta,t+"_mean_absolute_error_eV",average(w,f["a"],e))
        add(table,meta,"B_minus_A_Z_risk",average(w,b["Z"].astype(int)-a["Z"].astype(int),e))
        add(table,meta,"B_minus_A_coverage",average(w,b["L"].astype(int)-a["L"].astype(int),e))
        if ng>=3 and n>=5:
            change=b["a"]-a["a"]
            add(table,meta,"B_minus_A_mean_absolute_error_eV",average(w,change,e))
            qmap={"p05":.05,"p25":.25,"median":.5,"p75":.75,"p90":.9,"p95":.95} if ng>=10 else {"median":.5}
            for alpha,quant in zip(qmap,pct(change,w,e,list(qmap.values()),wt=="equal_host")):
                add(table,meta,alpha+"_of_paired_absolute_error_change_eV",quant)
        if pop=="all":
            add(table,meta,"D_B_minus_D_A",contrast["B"]-contrast["A"])
        if pop in ("all","both_low"):
            for x,y in ((0,0),(0,1),(1,0),(1,1)):
                cell=(a["Z"]==x)&(b["Z"]==y)
                detail=meta.copy()
                detail["cell_count"]=int((e&cell).sum())
                # Cell group counts already public for the whole cohort only when
                # they comprise multiple groups. Avoid a small joint host breakdown.
                nc=group_n(g,e&cell)
                detail["cell_hosts"]=nc if nc>=3 else None
                add(table,detail,f"transition_Z_A{x}_B{y}",average(w,cell,e))

def fixed_grid(table,frame,g,wt,w):
    for t,f in frame.items():
        for sc in (.05,.10,.20):
            low=f["s"]<=sc+EPS
            for sev in (.10,.15,.20):
                z=f["a"]>=sev-EPS
                meta=dict(track=t,weight=wt,spread_cutoff_eV=sc,error_cutoff_eV=sev,
                          low_events=int(low.sum()),low_hosts=group_n(g,low),low_Z=int((z&low).sum()),
                          higher_events=int((~low).sum()),higher_hosts=group_n(g,~low),higher_Z=int((z&~low).sum()))
                risk=average(w,z,low); high=average(w,z,~low)
                for name,val in (("low_Z_risk",risk),("higher_Z_risk",high),("D_low_minus_higher",risk-high),
                                  ("coverage",average(w,low,np.ones(len(g),bool)))):
                    add(table,meta,name,val)

def selective(table,frame,g,wt,w,multiplicity,unit_scale,ids):
    full=np.ones(len(g),bool)
    tie=np.asarray(ids)  # event_id is already the original SHA-256 tie key.
    total=multiplicity.sum(axis=1)
    for percent in (10,20,30,50):
        counts=(percent*total+99)//100
        result={}; coverage={}
        fraction=percent/100
        obs={}
        for t,f in frame.items():
            rank=np.lexsort((tie,f["s"]))
            bw=multiplicity[:,rank]
            before=np.cumsum(bw,axis=1)-bw
            selected=np.minimum(bw,np.maximum(0,counts[:,None]-before))
            require(np.array_equal(selected.sum(axis=1),counts),"Tied retention accounting")
            wsel=selected*unit_scale[rank][None,:]
            result[t]=divide(wsel@f["Z"][rank].astype(float),wsel.sum(axis=1))
            coverage[t]=divide(wsel.sum(axis=1),w.sum(axis=1))
            k=int(counts[0]); chosen=rank[:k]
            obs[t]={"selected":k,"hosts":len(np.unique(g[chosen])),"Z":int(f["Z"][chosen].sum()),
                    "cutoff_tie_count":int((f["s"]==f["s"][chosen[-1]]).sum()),
                    "cutoff_tie_retained":int((f["s"][chosen]==f["s"][chosen[-1]]).sum())}
        base=dict(weight=wt,retention_target=fraction,events=len(g),hosts=len(np.unique(g)),**{
            t+"_"+k:v for t in TRACKS for k,v in obs[t].items()})
        random={t:average(w,f["Z"],full) for t,f in frame.items()}
        diff={t:result[t]-random[t] for t in TRACKS}
        for t in TRACKS:
            meta=dict(**base,track=t)
            for key,val in (("selective_Z_risk",result[t]),("full_Z_reference",random[t]),
                            ("risk_minus_full_reference",diff[t]),("realized_weighted_coverage",coverage[t])):
                add(table,meta,key,val)
        meta=dict(**base,track="B_minus_A")
        for key,val in (("selective_Z_risk",result["B"]-result["A"]),("full_Z_reference",random["B"]-random["A"]),
                        ("risk_minus_full_reference",diff["B"]-diff["A"]),
                        ("realized_weighted_coverage",coverage["B"]-coverage["A"])):
            add(table,meta,key,val)
        require(np.allclose(result["B"]-result["A"],random["B"]-random["A"]+diff["B"]-diff["A"],atol=1e-13),
                "Retention decomposition failed")


def read_public_scalars(path):
    with path.open(encoding="utf8", newline="") as source:
        reader = csv.DictReader(source)
        require(tuple(reader.fieldnames or ()) == FIELDS, "Input schema mismatch")
        records = list(reader)
    ids = [r["event_id"] for r in records]
    g = np.array([r["host"] for r in records])
    require(len(ids) == len(set(ids)) == 362 and all(re.fullmatch(r"[0-9a-f]{64}", i) for i in ids),
            "Unexpected event keys or cohort")
    require(set(g) == {f"G{i:03d}" for i in range(1, 120)}, "Unexpected host coding")
    require(all(r["nA"] in ("5", "7") and all(r[k] in ("0", "1") for k in
                ("oxide", "u_proxy", "endpoint", "winding")) for r in records), "Invalid derived fields")
    y = np.array([float(r["y"]) for r in records])
    require(np.isfinite(y).all(), "Nonfinite reference")
    frame = {}
    for t in TRACKS:
        p = np.array([[float(r[t + "_" + m]) for m in MODELS] for r in records])
        require(np.isfinite(p).all(), "Nonfinite predicted barrier")
        s = np.ptp(p, axis=1)
        err = np.median(p, axis=1) - y
        frame[t] = dict(p=p, s=s, err=err, a=abs(err), L=s<=.10+EPS, Z=abs(err)>=.15-EPS,
                        U=p.max(axis=1)<=y-.15+EPS, O=p.min(axis=1)>=y+.15-EPS)
    oxide, proxy, endpoint, winding = (np.array([r[k] == "1" for r in records]) for k in
                                      ("oxide", "u_proxy", "endpoint", "winding"))
    populations = dict(oxide=oxide, nonoxide=~oxide, proxy_present=proxy, proxy_absent=~proxy,
                       proxy_unknown=np.zeros(len(g), bool), endpoint_flag_clear=~endpoint,
                       archived_winding_clear=~winding, both_flags_clear=~(endpoint|winding))
    return ids, g, frame, populations


def compute(path):
    ids, g, frame, populations = read_public_scalars(path)
    allpaths = np.ones(len(ids), bool)
    paths, per_host = draws(g, 491215, 5000)
    tab = {name: [] for name in TABLES}
    for wt in WEIGHTS:
        unit_scale = 1/per_host if wt == "equal_host" else np.ones(len(g))
        w = paths * unit_scale[None, :]
        contrast = {}
        for t, f in frame.items():
            contrast[t] = arm_table(tab["risk_summary"], f, t, wt, w, g, "all", allpaths, True)
            for name, mask in populations.items():
                arm_table(tab["risk_strata"], f, t, wt, w, g, name, mask, False)
        paired_table(tab["paired_path_summary"], frame, g, wt, w, allpaths, contrast)
        fixed_grid(tab["threshold_sensitivity"], frame, g, wt, w)
        selective(tab["risk_coverage"], frame, g, wt, w, paths, unit_scale, ids)
    return tab


def compare_table(rows, path):
    with path.open(encoding="utf8", newline="") as source:
        reader = csv.DictReader(source)
        require(list(rows[0]) == reader.fieldnames, "Aggregate header differs for " + path.name)
        archived = list(reader)
    require(len(rows) == len(archived), "Aggregate row count differs for " + path.name)
    summary = {wt: dict(rows=0, metadata_fields_checked=0, numeric_fields_checked=0,
                        metadata_mismatches=0, outside_tolerance=0, max_absolute_difference=0.0,
                        largest_difference=None) for wt in WEIGHTS}
    for row, frozen in zip(rows, archived):
        report = summary[row["weight"]]
        report["rows"] += 1
        for col, value in row.items():
            text = frozen[col]
            if col not in STAT_FIELDS or value is None or text == "":
                report["metadata_fields_checked"] += 1
                report["metadata_mismatches"] += (text != ("" if value is None else str(value)))
                continue
            expected = float(text)
            require(math.isfinite(expected) and math.isfinite(value), "Nonfinite aggregate number")
            difference = abs(value - expected)
            report["numeric_fields_checked"] += 1
            report["outside_tolerance"] += int(difference > ATOL)
            if difference > report["max_absolute_difference"]:
                report["max_absolute_difference"] = difference
                report["largest_difference"] = {
                    **{key:row[key] for key in ("population","track","arm","metric","retention_target",
                                                  "spread_cutoff_eV","error_cutoff_eV") if key in row},
                    "column": col, "historical": expected, "recomputed": value}
    return summary


def replay(data_path=None, evidence_dir=None, output_dir=None):
    """Recompute and compare every historical row; return a JSON-serializable audit summary."""
    if data_path is None:
        data_path = ROOT / "data" / BASENAME
        if not data_path.is_file():
            data_path = ROOT / "work/staging" / BASENAME
    data_path = Path(data_path)
    evidence_dir = Path(evidence_dir) if evidence_dir else ROOT / "evidence"
    tables = compute(data_path)
    report = {name: compare_table(rows, evidence_dir / (name + ".csv")) for name, rows in tables.items()}
    if output_dir is not None:
        output_dir = Path(output_dir)
        require(output_dir.resolve() != evidence_dir.resolve(), "Output folder overlaps frozen evidence")
        candidates = {n:output_dir / (n + ".csv") for n in TABLES}
        require(not any(f.exists() for f in candidates.values()), "Recomputed table already exists")
        output_dir.mkdir(parents=True, exist_ok=True)
        for name, rows in tables.items():
            with candidates[name].open("x", newline="", encoding="utf8") as output:
                writer = csv.DictWriter(output, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
    match = all(r["metadata_mismatches"] == r["outside_tolerance"] == 0 for t in report.values() for r in t.values())
    return dict(status="PASS" if match else "DIFFERENCES", seed=491215, host_draws=5000,
                event_count=362, host_count=119, absolute_tolerance=ATOL,
                input_sha256=hashlib.sha256(data_path.read_bytes()).hexdigest(), tables=report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path)
    parser.add_argument("--evidence-dir", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    result = replay(args.data, args.evidence_dir, args.output_dir)
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if result["status"] == "PASS" else 1)
