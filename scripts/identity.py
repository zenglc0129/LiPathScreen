"""Common shift cancellation and finite-cohort retention identity from the authorized scalar release."""
from pathlib import Path
import json,sys,csv,hashlib
import numpy as np
from matched import read,frames,retained,weights,interval,require
def scalars():
    p=Path('data/test_362_anonymized_paired_scalars.csv')
    return p if p.exists() else Path('work/staging')/p.name
def compute():
    x=read(scalars()); w=weights(x['host'])
    m=json.loads(Path('evidence/matched_7img_stats.json').read_bytes())
    arms={}; stats={}
    for t,(p,q,s,err,z,L) in frames(x):
        deviations=p-q[:,None]
        require(np.max(np.abs(np.median(deviations,axis=1)))==0,'nonzero center')
        translated=p-x['y'][:,None]
        residuals=[abs(np.ptp(deviations,axis=1)-s),abs(np.ptp(translated,axis=1)-s),abs(translated-(deviations+err[:,None])).ravel()]
        mx=[float(np.max(col)) for col in residuals]
        require(max(mx)<1e-12,'range identity')
        # Classification of common errors is based on the three margins individually.
        severe_over=(np.min(p,axis=1)>=x['y']+.15-1e-12)
        severe_under=(np.max(p,axis=1)<=x['y']-.15+1e-12)
        counts=dict(low=int(L.sum()),large_low=int((z&L).sum()),O=int((severe_over&L).sum()),U=int((severe_under&L).sum()),
                    other_large=int((z&L&~(severe_under|severe_over)).sum()))
        sel=retained(w,s,x['event_id'],.2)
        R=(w@z)/w.sum(1);K=(sel@z)/sel.sum(1)
        arms[t]=dict(n=len(q),errors=int(z.sum()),kept=int(sel[0].sum()),kept_errors=int(sel[0]@z),
                     low=counts,median_center_residual_eV=0.0,
                     max_abs_centered_range_error_eV=mx[0],max_abs_reference_shift_range_error_eV=mx[1],max_closure_error_eV=mx[2])
        stats[t+'.R']=R;stats[t+'.K']=K;stats[t+'.G']=K-R
    require([arms[t]['kept_errors'] for t in 'AB']==[13,55],'full retention')
    for v in 'RKG':stats['delta.'+v]=stats['B.'+v]-stats['A.'+v]
    residual=float(np.max(abs(stats['delta.K']-stats['delta.R']-stats['delta.G'])))
    require(residual<1e-12,'decomposition')
    pts={k:interval(v) for k,v in stats.items()}
    idx={'K':'selective_Z_risk','R':'full_Z_reference','G':'risk_minus_full_reference'}
    with Path('evidence/risk_coverage.csv').open(encoding='utf-8-sig') as f:
        rec={(v['track'],v['metric']):v for v in csv.DictReader(f) if v['weight']=='event' and float(v['retention_target'])==.2}
    for tag,entry in pts.items():
        k,v=tag.split('.')
        cell=rec['B_minus_A' if k=='delta' else k,idx[v]]
        require(all(abs(float(cell[i])-entry[j])<1e-12 for i,j in [('estimate','estimate'),('ci_low','lo'),('ci_high','hi')]),'R49 crosswalk')
    msg=[]
    for name,table in [('Full cohort',pts),('Seven-image stratum',m['metrics'])]:
        def render(t):
            r=table['delta.'+t]
            return (f"{100*r['estimate']:.1f} ({r['lo']*100:.1f}, {r['hi']*100:.1f})").replace('-','−')
        require(table['delta.G']['lo']<0<table['delta.G']['hi'],'interval sign')
        msg.append(f"{name}. The retained-risk difference was {render('K')} percentage points. The difference before selection was {render('R')} points and the difference in departures from random selection was {render('G')} points.")
    msg.append('The intervals for differences in relative screening gain include zero. They establish neither a difference in gain nor equivalence. Equation (5) is a descriptive decomposition of observed cohort risks and does not identify a causal effect.')
    return dict(arms=arms,statistics=pts,retention_identity_max_residual=residual,interpretation=msg,
                identity='median(delta)=0, b-y=(b-q)+(q-y). The range of b equals the range of b-q and that of b-y up to floating-point precision.')
def check():
    r=compute()
    require(r==json.loads(Path('evidence/shift_identity.json').read_bytes()),'changed shift or risk results')
    return r
if __name__=='__main__':
    if '--write' in sys.argv:
        Path('evidence/shift_identity.json').write_text(json.dumps(compute(),ensure_ascii=False,allow_nan=False,indent=2)+'\n',encoding='utf8')
    r=check()
    print('PASS. 724 triplets. Maximum retention identity discrepancy',r['retention_identity_max_residual'])
    for line in r['interpretation']:print(line)
