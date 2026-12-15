"""Generate S5b/S5c with --write and verify S2-S8 against local aggregate evidence."""
import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

EVIDENCE = Path("evidence")
ADDITION = EVIDENCE / "S5b.md"
SUPPLEMENT = Path("paper/supplementary_material.md")
TABLE = re.compile(r"^\*\*TABLE S(\d+[a-z]?)\.\*\*", re.MULTILINE)
tables = {}


def verify(ok, label):
    if not ok:
        raise ValueError("Table check failed: " + label)


def read(name):
    with (EVIDENCE / (name + ".csv")).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def fmt(x,n=1,k=1):
    s=f'{float(x)*k:.{n}f}'
    return s.lstrip('-') if float(s)==0 else s.replace('-','−')


def ci(x):
    a,b,c=[fmt(x[z],1,100) for z in ('estimate','ci_low','ci_high')]
    return f'{a} ({b}, {c})'


def group(name,keys):
    ans={}
    for r in read(name):
        if r['weight']!='event':continue
        ans.setdefault(tuple(r[k] for k in keys.split()),{})[r['metric']]=r
    return ans


def row(vals):return '| '+' | '.join(str(x) for x in vals)+' |'


def emit(n,h,rows):
    fields=h.split(';')
    verify(all(len(r)==len(fields) for r in rows), f'S{n} row width')
    tables[str(n)]='\n'.join([row(fields),row(['---']*len(fields)),*map(row,rows)])


def legacy_tables():
    """Reconstruct the original seven data grids including both development cohorts."""
    rows=[]
    for (t,a),q in group('risk_summary','track arm').items():
        if 'Z_risk' not in q:continue
        rows.append([t+' '+a,ci(q['Z_risk']),*[fmt(q[m+'_eV']['estimate'],3) for m in ('mean_signed_error','mean_absolute_error','median_absolute_error','p90_absolute_error','p95_absolute_error')]])
    emit(2,'Band and arm;Risk (%) with interval;Bias;MAE;Median;P90;P95',rows)
    rows=[]
    for (p,),q in group('paired_path_summary','population').items():
        r=q['A_Z_risk']
        rows.append([p.replace('_',' ').capitalize().replace(' a ',' A ').replace(' b ',' B '),r['events'],r['hosts'],r['A_Z'],r['B_Z'],ci(q['B_minus_A_Z_risk']),fmt(q['median_of_paired_absolute_error_change_eV']['estimate'],3)])
    emit(3,'Low spread;Events;Hosts;A errors;B errors;Change (points);Δa (eV)',rows)
    rows=[]
    for (f,t),q in group('risk_coverage','retention_target track').items():
        r=q['selective_Z_risk']
        rows.append([fmt(f,0,100)+'%',t.replace('B_minus_A','B − A'),r[t+'_hosts'] if t in 'AB' else '—',r[t+'_Z']+'/'+r[t+'_selected'] if t in 'AB' else '—',ci(r),ci(q['risk_minus_full_reference'])])
    emit(4,'Target;Band;Hosts;Errors/kept;Risk or gap;Departure or gap',rows)
    rows=[]
    for (t,s,a),q in group('threshold_sensitivity','track spread_cutoff_eV error_cutoff_eV').items():
        r=q['coverage']
        rows.append([t,fmt(s,2),fmt(a,2),r['low_Z']+'/'+r['low_events'],r['higher_Z']+'/'+r['higher_events'],fmt(r['estimate'],1,100),ci(q['D_low_minus_higher'])])
    emit(5,'Band;s;a;Low;Higher;Kept (%);D (points)',rows)
    rows=[]
    names=dict(oxide='Oxide',nonoxide='Other',proxy_present='Flag +',proxy_absent='Flag −',endpoint_flag_clear='Ends',archived_winding_clear='Winding',both_flags_clear='Both')
    gr=group('risk_strata','track population arm')
    for (t,p,a),q in gr.items():
        if a!='all' or p not in names:continue
        h,l=[gr[t,p,side]['Z_risk'] for side in ['higher','low']]
        r=q['Z_risk']
        rows.append([t+' '+names[p],r['events']+'/'+r['hosts'],r['z'],l['z']+'/'+l['events'],h['z']+'/'+h['events'],l['hosts']+'/'+h['hosts'],ci(gr[t,p,'low_vs_higher']['D_low_minus_higher'])])
    emit(6,'Band and subset;n/g;Errors;Low;Higher;Groups;D (points)',rows)
    prior=Path('evidence/prior_development_pairs.csv')
    prhash='23c0d06bb718da34e17e6eaf1ca51489fe8fb847bd06c44fedc00132bf29ffab'
    verify(hashlib.sha256(prior.read_bytes()).hexdigest()==prhash, 'prior development digest')
    for new in [True,False]:
        rows=[]
        for r in read('geometry_stress_events' if new else 'prior_development_pairs'):
            if not new and r['model']!='mp':continue
            def pair(field):
                return ' / '.join(fmt(r[k+'_'+field],3) for k in ('linear','idpp'))
            rows.append([('C' if new else 'P')+str(len(rows)+1).zfill(2),r['linear_any_pair_species'] if new else {'low_O':'O','low_U':'U','replacement_under':'Substitute','normal_control':'Control'}[r['reason']],pair('any_pair_interior_min_A' if new else 'any_pair_interior_A'),pair('median_error_eV'),pair('spread_eV'),fmt(r['delta_abs_median_error_eV'],3)])
        verify(len(rows)==(11 if new else 12), 'development denominator')
        emit(7 if new else 8,'Case;'+('Pair' if new else 'Class')+';Distance (Å);Signed error;Spread;Δa',rows)


def matched_tables():
    stats = json.loads((EVIDENCE / "matched_7img_stats.json").read_text(encoding="utf-8"))
    comp, arms, paired = (stats[k] for k in ("composition", "arms", "paired"))
    metrics, boot = stats["metrics"], stats["bootstrap"]
    full, both = paired["all"], paired["both_low"]
    total, reps = full["n"], boot["resamples"]
    verify(comp["all"]["n"] == comp["5"]["n"] + comp["7"]["n"] == 362, "strata")
    verify(comp["7"]["n"] == total == 85 and boot["groups"] == full["hosts"], "matched group")
    verify(reps == 5000 and boot["unit"] == "host" and boot["percentiles"] == [2.5, 97.5],
           "resampling protocol")
    for name, m in metrics.items():
        verify(m["valid"] + m["invalid"] == reps, name + " draws")

    rows = []
    for key in ("all", "5", "7"):
        r = comp[key]
        counts = [f"{r[c]} ({fmt(r[c] / r['n'], 1, 100)})"
                  for c in ("oxide", "u_proxy", "endpoint", "winding", "either")]
        rows.append([key.capitalize(), f"{r['n']}/{r['hosts']}", *counts])
    emit("5b", "A images;n/g;Oxide;U proxy;Endpoint;Winding;Either", rows)

    def estimate(name):
        m = metrics[name]
        verify(m["lo"] <= m["hi"], name + " interval")
        return ci(dict(estimate=m["estimate"], ci_low=m["lo"], ci_high=m["hi"]))

    def arm_count(t, key):
        r = arms[t][key]
        return f"{r['z']}/{r['n']} ({r['hosts']})"

    rows = []
    for key, field, label in (
        ("all", "R", "Full risk R"),
        (None, "coverage", "Low-spread coverage"),
        ("low", "L", "Low-spread risk L"),
        ("higher", "H", "Higher-spread risk H"),
        (None, "D", "D = L − H"),
        ("kept", "K", "Retained risk K"),
        (None, "G", "G = K − R"),
    ):
        if key:
            rows.append([key.capitalize() + " counts", arm_count("A", key), arm_count("B", key), "—"])
        rows.append([label, *(estimate(t + "." + field) for t in ("A", "B", "delta"))])
    verify(both["n"] == both["hosts"] == 1, "single both-low event")
    rows.append(["Both low counts", f"{both['10'] + both['11']}/1 (1)",
                 f"{both['01'] + both['11']}/1 (1)", "—"])
    emit("5c", "Measure;A;B;B − A", rows)

    # The following text describes this frozen cohort. Fail if a new input
    # would invalidate its sample sizes, degeneracy or resampling notes.
    verify(arms["A"]["all"]["n"] == arms["B"]["all"]["n"] == total, "complete events")
    verify(arms["A"]["kept"]["n"] == arms["B"]["kept"]["n"] == 17, "20% retention")
    verify(arms["A"]["low"]["n"] == 5 and arms["B"]["low"]["n"] == 2, "low sample")
    verify(both["01"] == 1 and full["10"] == 0 and arms["B"]["low"]["z"] == 2, "sparse cells")
    verify(sum(full[c] for c in ("00", "01", "10", "11")) == total, "paired total")
    for name, m in metrics.items():
        prefix, key = name.split(".")
        if prefix == "both_low":
            expected = metrics["both_low.A"]["valid"]
        elif key in ("L", "D"):
            expected = metrics[prefix + ".L"]["valid"]
        else:
            expected = reps
        verify(m["valid"] == expected, name + " valid draws")
    valid = [metrics[t + ".L"]["valid"] for t in ("A", "B", "delta")]
    return f"""**TABLE S5b.** Composition of the test cohort by image count on the archived band A. The n/g column gives directed events and host groups. Other entries are event counts with row percentages in parentheses. The U proxy denotes the element combination in Sec. S5.B. Either counts events with endpoint ambiguity, a winding discrepancy or both. Host groups can span strata.

> Alt text. Both ambiguity flags are more frequent in the seven-image stratum than in the five-image stratum.

{tables["5b"]}

**TABLE S5c.** Paired results for the {total} test events from {full['hosts']} groups with seven images on both the archived band A and the interpolated band B. All pairs were complete. Count rows give large errors/events (groups). Large errors are absolute errors of at least 0.15 eV in the median prediction. Low spread means a range of at most 0.10 eV. Risks and low-spread coverage are percentages. Differences, including D and G, are in percentage points.

> Alt text. Among {total} matched events, {full['01']} cross into large error on B and none cross out. Only one event has low spread on both bands.

{tables["5c"]}

L and H refer to the low- and higher-spread sets. K uses the 17 smallest spreads on each band (20% retention). G compares K with the expected risk under uniform random retention. Parentheses on estimates give pointwise 95% percentile intervals from {reps} paired host bootstrap draws with selection repeated in each draw.

For L and D, {valid[0]} draws on A, {valid[1]} on B and {valid[2]} for B − A had nonempty denominators. All other displayed intervals used {reps} draws. Only five events on A and two on B had low spread. These comparisons are exploratory. Both B events had large errors, so every nonempty resample gave 100% risk.

Of the {total} pairs, {full['00']} were within tolerance on both bands. Large errors occurred on B alone for {full['01']} events, on A alone for none and on both for {full['11']}. The single event with low spread on both bands had a large error only on B. It appeared in {metrics['both_low.A']['valid']} draws. We report its counts without inference.
"""


def parse_grid(text):
    lines = [line.strip() for line in text.splitlines() if line.lstrip().startswith("|")]
    verify(len(lines) >= 3 and all(line.endswith("|") for line in lines), "Markdown grid")
    grid = [[x.strip() for x in line[1:-1].split("|")] for line in lines]
    verify(all(re.fullmatch(r":?-{3,}:?", token) for token in grid[1]), "Markdown separator")
    return grid


def compare(doc, keys):
    # Only cells matter. Captions, alternative text and adjacent notes may be edited.
    found = list(TABLE.finditer(doc))
    for key in keys:
        hits = [i for i, match in enumerate(found) if match[1] == key]
        verify(len(hits) == 1, f"S{key} caption missing or repeated")
        i = hits[0]
        stop = found[i + 1].start() if i + 1 < len(found) else len(doc)
        block = doc[found[i].end():stop]
        actual = parse_grid(block)
        expected = parse_grid(tables[key])
        verify(len(actual) == len(expected), f"S{key} row count")
        for j, (a, b) in enumerate(zip(actual, expected)):
            verify(len(a) == len(b), f"S{key} row {j} width")
            if j == 1:
                continue
            for k, (x, y) in enumerate(zip(a, b), 1):
                verify(x == y, f"S{key} row {j}, column {k}: {x!r} vs {y!r}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true", help="Write only evidence/S5b.md.")
    args = cli.parse_args()
    legacy_tables()
    addition = matched_tables()
    source = SUPPLEMENT if SUPPLEMENT.exists() else EVIDENCE / "R49_supplement.md"
    doc = source.read_text(encoding="utf-8-sig")
    compare(doc, [str(i) for i in range(2, 9)])
    added = ("5b", "5c")
    if source == SUPPLEMENT and any(key in TABLE.findall(doc) for key in added):
        compare(doc, added)
    if args.write:
        ADDITION.write_text(addition, encoding="utf-8", newline="\n")
    compare(ADDITION.read_text(encoding="utf-8-sig"), added)
    print(f"PASS | S2-S8 in {source} | 23 development pairs | S5b/S5c in {ADDITION}")


if __name__ == "__main__":
    main()
