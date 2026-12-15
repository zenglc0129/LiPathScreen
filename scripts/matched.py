"""Retrospective seven-image comparison. This module uses only authorized scalar data."""
from pathlib import Path
import csv, json, hashlib
import numpy as np
MODELS=('mp','omat','chgnet')
EPS=1e-12
SEED,N=491215,5000
FIELDS='event_id host nA oxide u_proxy endpoint winding A_mp A_omat A_chgnet B_mp B_omat B_chgnet y'.split()

def require(c,reason):
    if not c: raise ValueError(reason)

def read(path):
    import re
    with Path(path).open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        require(reader.fieldnames==FIELDS,'scalar schema')
        rows=sorted(reader,key=lambda r:r['event_id'])
    require(len(rows)==len({r['event_id'] for r in rows})==362,'cohort')
    require(all(len(r)==len(FIELDS) and re.fullmatch('[0-9a-f]{64}',r['event_id']) for r in rows),'invalid key')
    require({r['host'] for r in rows}=={f'G{i:03}' for i in range(1,120)},'group index')
    x={k:np.array([r[k] for r in rows],dtype=str if j<2 else int if j<7 else float) for j,k in enumerate(FIELDS)}
    require(all(np.isfinite(x[k]).all() for k in FIELDS[2:]),'non-finite')
    require(all(set(x[k])<={0,1} for k in FIELDS[3:7]),'flag')
    require(np.sum(x['nA']==5)==277 and np.sum(x['nA']==7)==85,'image counts')
    x['either']=x['winding']|x['endpoint']
    return x

def weights(g):
    keys,idx=np.unique(g,return_inverse=True)
    n=len(keys)
    p=np.random.default_rng(SEED).integers(n,size=(N,n))
    f=np.zeros((N+1,n),dtype='int32')
    f[0]=1
    np.add.at(f,(np.arange(1,N+1)[:,None],p),1)
    return f[:,idx]

def rate(x,y):
    return np.divide(x,y,out=np.full_like(y,np.nan,dtype=float),where=y>0)

def interval(a):
    ok=np.isfinite(a[1:])
    vals=a[1:][ok]
    lo,hi=np.quantile(vals,[.025,.975]) if len(vals) else (None,None)
    return dict(estimate=float(a[0]) if np.isfinite(a[0]) else None,lo=lo,hi=hi,valid=len(vals),invalid=N-len(vals))

def retained(w,s,ids,f):
    ix=np.lexsort((ids,s))
    tot=w.sum(1)
    k=np.ceil(tot*f).astype(int)
    ordered=w[:,ix]
    kept=np.minimum(ordered,np.maximum(0,k[:,None]-ordered.cumsum(1)+ordered))
    require(np.array_equal(kept.sum(1),k),'selection multiplicities')
    return kept[:,np.argsort(ix)]

def frames(x):
    for t in 'AB':
        p=np.stack([x[t+'_'+m] for m in MODELS],axis=1)
        q=np.median(p,axis=1)
        err=q-x['y']
        s=np.ptp(p,axis=1)
        yield t,(p,q,s,err,abs(err)>=.15-EPS,s<=.10+EPS)

def analyze(path):
    full=read(path)
    composition={}
    for key in ['all','5','7']:
        m=np.ones(362,bool) if key=='all' else full['nA']==int(key)
        composition[key]=dict(n=int(m.sum()),hosts=len(set(full['host'][m])),
          **{k:int(full[k][m].sum()) for k in ['oxide','u_proxy','endpoint','winding','either']})
    x={k:v[full['nA']==7] for k,v in full.items()}
    g=x['host']
    w=weights(g)
    n=w.sum(1)
    obs={}; arms={}; z={}; low={}
    for t,(p,q,s,err,Z,L) in frames(x):
        z[t]=Z; low[t]=L
        a=arms[t]={}
        k=retained(w,s,x['event_id'],.2)
        for tag,m in [('all',np.ones(len(g),bool)),('low',L),('higher',~L),('kept',k[0]>0)]:
            a[tag]=dict(n=int(m.sum()),hosts=len(set(g[m])),z=int(Z[m].sum()))
        R=w@Z/n; cov=w@L/n
        LR=rate(w@(Z&L),w@L); HR=rate(w@(Z&~L),w@(~L))
        K=k@Z/k.sum(1)
        arm=dict(R=R,L=LR,H=HR,coverage=cov,D=LR-HR,K=K,G=K-R)
        obs.update({t+'.'+str(label):v for label,v in arm.items()})
    for label in arm:
        obs['delta.'+label]=obs['B.'+label]-obs['A.'+label]
    discrepancy=float(np.max(abs(obs['delta.K']-obs['delta.R']-obs['delta.G'])))
    require(discrepancy<1e-12,'paired identity')
    pairs={}
    for tag,m in [('all',np.ones(len(g),bool)),('both_low',low['A']&low['B'])]:
        a=pairs[tag]=dict(n=int(m.sum()),hosts=len(set(g[m])))
        d=w@m
        for code in ('00','01','10','11'):
            select=m&(z['A']==int(code[0]))&(z['B']==int(code[1]))
            a[code]=int(select.sum())
            obs[tag+'.p'+code]=rate(w@select,d)
        for t in 'AB':
            obs[tag+'.'+t]=rate(w@(m&z[t]),d)
        obs[tag+'.delta']=obs[tag+'.B']-obs[tag+'.A']
    return dict(composition=composition,arms=arms,paired=pairs,metrics={s:interval(v) for s,v in obs.items()},
      bootstrap=dict(seed=SEED,resamples=N,groups=len(set(g)),percentiles=[2.5,97.5],unit='host'),
      precision_max_error=discrepancy,small_arms=[t+'.'+a for t in arms for a in arms[t] if arms[t][a]['hosts']<10]+[a for a,v in pairs.items() if v['hosts']<10],
      conventions=dict(G='K minus R, the negative of relative screening gain',coverage='low-spread fraction',delta='B minus A',L='risk within low',H='risk within higher',D='L minus H',K='smallest 20% spread, ceiling',matrix='A first, B second, one denotes large error'))
