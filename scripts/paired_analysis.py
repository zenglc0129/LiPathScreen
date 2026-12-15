"""Paired risk estimates for archived and interpolated migration paths."""
from pathlib import Path
import argparse, csv, json, hashlib, re, sys
from collections import defaultdict
import numpy as np

SEED=491215
N=5000
EPS=1e-12
MODELS=['mp','omat','chgnet']
PINS={'test_362_anonymized_paired_scalars.csv':'7cef6421e5e954b98205c28ec10c466edd88a53257eace976f39844a44f4060f',
      'dev_168_events_paired.csv':'ed7abd5139ead799c2c6ed60b3b27f9d359c3525a25401576ca06be6c164779e',
      'dev_image_profiles_P01_P12_C01_C11.csv':'d9b44f1f34960e0666fb0767532af60b345c723521f187e1fea430e2b765b33e'}
def load(path):
    manifest=json.loads((path/'MANIFEST.json').read_bytes())
    for name,h in PINS.items():
        file=path/'data'/name
        assert hashlib.sha256(file.read_bytes()).hexdigest()==h==manifest['data/'+name]
        with file.open(encoding='utf-8-sig',newline='') as inp:yield list(csv.DictReader(inp))
def derive(rows,band):
    p=np.array([[float(d[band+'_'+m]) for m in MODELS] for d in rows])
    y=np.array([float(d['y']) for d in rows])
    assert np.isfinite(p).all() and np.isfinite(y).all()
    mid=np.sort(p,axis=1)[:,1]
    spread=p.max(1)-p.min(1)
    large=np.abs(mid-y)>=0.15-EPS
    low=spread<=0.10+EPS
    return dict(p=p,y=y,mid=mid,s=spread,z=large,l=low,
                O=(p-y[:,None]>=0.15-EPS).all(1),U=(p-y[:,None]<=-0.15+EPS).all(1))
def analyze(rows):
    # Sorted control flow uses the released digest directly, never its hash.
    ids=[r['event_id'] for r in rows]
    n=len(rows)
    assert len(set(ids))==n and all(re.fullmatch('[a-f0-9]{64}',u) for u in ids)
    hosts,ix=np.unique([r['host'] for r in rows],return_inverse=True)
    g=len(hosts)
    blocks=[np.flatnonzero(ix==j) for j in range(g)]
    A,B=derive(rows,'A'),derive(rows,'B')
    za,zb=A['z'],B['z']
    la,lb=A['l'],B['l']
    flags=np.array([bool(int(r['winding']) or int(r['endpoint'])) for r in rows])
    masks={'full':np.ones(n,bool),'low_B':lb,'both_low':la&lb,'only_B':lb&~la,
           'only_A':la&~lb,'neither':~(la|lb),'low_A':la,'unflagged':~flags}
    def selected(m):
        na,nb=int(za[m].sum()),int(zb[m].sum())
        tab=np.bincount(za[m].astype(int)*2+zb[m],minlength=4)
        assert nb-na==tab[1]-tab[2]
        return dict(events=int(m.sum()),hosts=int(np.unique(ix[m]).size),A=na,B=nb,
                    percent_A=100*na/int(m.sum()),percent_B=100*nb/int(m.sum()),
                    gap_pp=100*(nb-na)/int(m.sum()),matrix_00_01_10_11=tab.tolist())
    out={k:selected(m) for k,m in masks.items()}
    for name,f in [('A',A),('B',B)]:
        out['low_'+name]['counts_O_U']=[int((f['l']&f[key]).sum()) for key in ('O','U')]
    # Expand whole sampled hosts to an explicit repeated event list. Rank by (s,event_id).
    rank=[]
    for f in (A,B):
        order=sorted(range(n),key=lambda i:(f['s'][i],ids[i]))
        rank.append(np.argsort(order))
    groups=np.random.default_rng(SEED).integers(0,g,size=(N,g))
    label=['full','low_B','both_low','only_B','only_A','neither','low_A']
    sims=defaultdict(list)
    denominators=[]
    for j in range(-1,N):
        ind=np.arange(n) if j<0 else np.concatenate([blocks[h] for h in groups[j]])
        for k in label:
            subset=ind[masks[k][ind]]
            if k=='low_B':denominators.append(len(subset))
            if len(subset)==0:continue
            sa,sb=za[subset].mean(),zb[subset].mean()
            if j>=0:sims[k].append([sa,sb,sb-sa])
        k=(len(ind)+4)//5
        ra,rb=za[ind].mean(),zb[ind].mean()
        ia,ib=[ind[np.argsort(r[ind],kind='stable')[:k]] for r in rank]
        ka,kb=za[ia].mean(),zb[ib].mean()
        ga,gb=ra-ka,rb-kb
        assert abs((kb-ka)-((rb-ra)+(ga-gb)))<2e-15
        values=np.array([ka,kb,kb-ka,ga,gb,ga-gb])
        if j<0:
            out['budget20']=dict(slots=k,A=int(za[ia].sum()),B=int(zb[ib].sum()),
                hosts_A=len(set(ix[ia])),hosts_B=len(set(ix[ib])),events_in_common=len(set(ia)&set(ib)),
                lower_bound_B=max(0,k-int((~zb).sum())),estimates=(values*100).tolist())
        else:sims['budget20'].append(values)
    # Independent algebraic check by host totals, with no expansion or ranking.
    def totals(mask):
        return np.bincount(ix,weights=mask.astype(int),minlength=g)[groups].sum(1)
    den=totals(lb)
    assert np.array_equal(den,denominators[1:])
    valid=den>0
    check=(totals(zb&lb)-totals(za&lb))[valid]/den[valid]
    discrepancy=np.max(np.abs(check-np.array(sims['low_B'])[:,2]))
    assert discrepancy<1e-14
    out['low_B'].update(bootstrap_n_range=[int(den.min()),int(den.max())],
        host_total_max_abs_difference=float(discrepancy),bootstrap_n_unique=int(len(np.unique(den))))
    for k in label+['budget20']:
        v=np.array(sims[k])
        out[k].update(valid=len(v),empty=N-len(v),CI95=(np.percentile(v,[2.5,97.5],axis=0,method='linear').T*100).tolist())
    # A single represented host carries no independent interval evidence.
    for k in label:
        if out[k]['hosts']<2:
            out[k]['CI95']=None
    return out
def develop(dev,images):
    assert len(dev)==len({x['event_id'] for x in dev})==168 and len(set(r['host'] for r in dev))==59
    a,b=derive(dev,'A'),derive(dev,'B')
    up=(b['p']>a['p']+EPS).all(1)
    o=b['l']&b['O']; u=b['l']&b['U']; inside=b['l']&~b['z']
    bycase={r['case']:r for r in dev if r['case']}
    prof=defaultdict(dict)
    for r in images:prof[r['case'],r['band'],r['model']][int(r['image'])]=float(r['energy_eV'])
    for (case,band,model),values in prof.items():
        assert len(values)==(int(bycase[case]['nA']) if band=='A' else 7)
        assert abs(max(values.values())-values[0]-float(bycase[case]['y' if model=='dft' else band+'_'+model]))<1e-12
    p06=[prof['P06','B',m] for m in MODELS]
    assert all(max(q,key=q.get)==0 for q in p06) and len({min(q.values()) for q in p06})==3
    p05=[prof['P05',band,m] for band,m in [('A','dft')]+[(w,m) for w in ('A','B') for m in MODELS]]
    end=[q[max(q)]-q[0] for q in p05]
    assert end[0]>0>max(end[1:])
    assert all(float(bycase['P03']['B_'+m])>float(bycase['P03']['A_'+m]) for m in MODELS)
    short=np.array([float(r['B_dmin'])<1 for r in dev])
    assert not (short&b['l']).any()
    p=[bycase[f'P{k:02}'] for k in range(1,8)]
    c=[r for r,flag in zip(dev,short) if flag]
    assert len(c)==11 and all(r['case'].startswith('C') for r in c)
    alt=derive(p+c,'IDPP')
    assert alt['O'][:4].all() and alt['U'][4:7].all() and alt['O'][7:].all()
    assert np.flatnonzero(~alt['l'][:7]).tolist()==[3] and not alt['l'][7:].any()
    return dict(events=len(dev),hosts=len(set(r['host'] for r in dev)),profiles=len(prof),
      low=int(b['l'].sum()),O=int(o.sum()),U=int(u.sum()),within=int(inside.sum()),
      O_all_up=int((o&up).sum()),within_all_up=int((inside&up).sum()),
      short_high=int(short.sum()),p05_endpoints=end,p06_minima=[min(q.values()) for q in p06])
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('release',type=Path)
    parser.add_argument('--out',type=Path,default=Path('paired_results.json'))
    args=parser.parse_args()
    if not __debug__:raise RuntimeError('Assertions required')
    if args.out.resolve().is_relative_to(args.release.resolve()):raise ValueError('Keep outputs outside the frozen package')
    test,dev,images=load(args.release)
    assert len(test)==362 and len(set(r['host'] for r in test))==119
    small=[r for r in test if int(r['nA'])==7]
    assert len(small)==85 and len(set(r['host'] for r in small))==48
    full=analyze(test)
    seven=analyze(small)
    data=dict(python=sys.version.split()[0],numpy=np.__version__,inputs=PINS,seed=SEED,draws=N,eps_eV=EPS,
              convention='Pointwise percentiles of nonempty draws, risks in percent, differences in percentage points. Each cohort restarts the RNG. Only the full-cohort low_B interval is new in the text.',
              CI95_columns=['risk_A','risk_B','risk_B_minus_A'],budget20_columns=['risk_A','risk_B','risk_B_minus_A','gain_A','gain_B','gain_A_minus_B'],
              full=full,seven=seven,development=develop(dev,images))
    args.out.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n',encoding='utf8')
    print('B threshold, same events:',full['low_B'])
    print('Independent development checks:',data['development'])
if __name__=='__main__':main()
