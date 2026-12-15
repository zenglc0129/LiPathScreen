"""Trace all three MLIP curves to paired signed shifts and geometry. No fitted model or raw geometry needed."""
from pathlib import Path
import statistics as st, csv, io, hashlib,json,math,sys,collections as co
P=Path('evidence')
T=.15;EPS=1e-12
M=['mp','omat','chgnet']
def verify(v,txt):
    if not v:raise ValueError(txt)
def rows(file):
    with (P/file).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def csvout(items):
    s=io.StringIO(newline='')
    w=csv.DictWriter(s,fieldnames=items[0],lineterminator='\n')
    w.writeheader();w.writerows(items);return s.getvalue().encode()
def key(r):return r['event_id'] if 'event_id' in r else hashlib.sha256(r['path_id'].encode()).hexdigest()
def basic(r,t,v,y):
    for m,b in zip(M,v):r[t+'_'+m]=b
    q=st.median(v); s=max(v)-min(v); e=q-y
    r[t+'_q']=q;r[t+'_s']=s;r[t+'_e']=e
    r[t+'_L']=int(s<=.1+EPS);r[t+'_Z']=int(abs(e)>=T-EPS)
    r[t+'_sign']='O' if min(v)>=y+T-EPS else 'U' if max(v)<=y-T+EPS else 'other' if r[t+'_Z'] else 'within'
def calc():
    grid={r['event_sha256']:r for r in rows('dev_grid.csv')}
    geo={(r['event_id'],r['band']):r for r in rows('dev_geometry.csv')}
    labels={}
    for prefix,items in [('P',[r for r in rows('prior_development_pairs.csv') if r['model']=='mp']),('C',rows('geometry_stress_events.csv'))]:
        for i,r in enumerate(items,1):labels[key(r)]=(prefix+str(i).zfill(2),r)
    verify(len(labels)==23 and len(geo)==359 and len(grid)==168,'coverage')
    raw=co.defaultdict(list)
    for r in rows('dev_profiles.csv'):
        k,t,m=r['event_id'],r['band'],r['model']
        verify(k in grid and r['case']==labels.get(k,('',))[0],'membership')
        raw[k,t,m].append(r)
    verify(len(raw)==168*7+23*3,'profile inventory')
    curves={}
    for tag,recs in raw.items():
        recs.sort(key=lambda r:int(r['image']))
        n=int(grid[tag[0]]['nA']) if tag[1]=='A' else 7
        verify([int(r['image']) for r in recs]==list(range(n)) and all(int(r['n'])==n for r in recs),'grid')
        energy=[float(r['energy_eV']) for r in recs]
        force=[float(r['force_eVA']) for r in recs if r['force_eVA']!='']
        verify(len(force)==n or (tag[2]=='dft' and not force),'force profiles')
        verify(abs(energy[0])<1e-10 and all(math.isfinite(x) for x in energy+force),'numeric profile')
        curves[tag]=max(energy)-energy[0],max(force,default=None)
    diffs=co.defaultdict(list); out=[]
    def equal(category,a,b):
        d=abs(float(a)-float(b))
        diffs[category].append(d)
        verify(d<1e-12,category+' discrepancy '+str(d))
    for i,(k,d) in enumerate(sorted(grid.items()),1):
        c,item=labels.get(k,('',None))
        a=geo[k,'A'];b=geo[k,'B']
        y=float(d['y_eV']);equal('DFT',y,curves[k,'A','dft'][0])
        r=dict(event_id=k,dev_id=f'DEV{i:03d}',host=d['dev_group'],case=c,formula=a['formula'],family=a['family'],nA=int(d['nA']),y=y,
            endpoint=a['endpoint'],winding=a['winding'],dft_force_peak=curves[k,'A','dft'][1])
        for t in ['A','B','IDPP']:
            exists=t!='IDPP' or c
            g=geo[k,t] if exists else {}
            if exists:
                verify(g['case']==c and g['band']==t,'case order')
                v=[curves[k,t,m][0] for m in M]
                basic(r,t,v,y)
            else:
                for f in M+['q','s','e','L','Z','sign']:r[t+'_'+f]=''
            for m in M:r[t+'_'+m+'_force_peak']=curves[k,t,m][1] if exists else ''
            for f in ['dmin','li_min','li_x','li_anion','li_anion_x','detour','host_rms','host_max','host_rms_max','peak_image','peak_at_endpoint','gate_delta']:
                r[t+'_'+f]=g.get(f,'')
            if not exists:continue
            if t!='IDPP':
                tag='A' if t=='A' else 'B7'
                equal('T1',r[t+'_q'],d['q_'+tag+'_eV'])
            if c and t!='A':
                l='linear_' if t=='B' else 'idpp_'
                for field,f in [('q','median_eV'),('e','median_error_eV'),('s','spread_eV')]:
                    equal('case_energies',r[t+'_'+field],item[l+f])
                equal('case_distances',g['dmin'],item[l+('any_pair_interior_A' if c.startswith('P') else 'any_pair_interior_min_A')])
        if c:equal('case_delta',abs(r['IDPP_e'])-abs(r['B_e']),item['delta_abs_median_error_eV'])
        r['shift']=r['B_q']-r['A_q']
        equal('signed_closure',r['shift']+r['A_e'],r['B_e'])
        r['B_class']='higher' if not r['B_L'] else r['B_sign']
        r['transition']=''
        r['template_check']=''
        if r['B_L'] and r['B_Z']:
            r['transition']='new' if not r['A_Z'] else 'persistent' if r['A_e']*r['B_e']>0 else 'reversal'
            # Descriptive checks on numerical predictions from the plan, no causal assignment.
            r['template_check']='outside'
            if r['B_sign']=='O' and r['shift']>.20 and not r['A_Z']:r['template_check']='positive shift'
            if r['B_sign']=='U' and r['A_sign']=='U' and r['A_e']<=-.19:r['template_check']='negative residual'
        out.append(r)
    n=co.Counter(r['B_class'] for r in out)
    low=[r for r in out if r['B_L'] and r['B_Z']]
    def info(v):
        return dict(events=len(v),hosts=len(set(r['host'] for r in v)),a5=sum(r['nA']==5 for r in v),
                a_large=sum(r['A_Z'] for r in v),transition=dict(co.Counter(r['transition'] for r in v if r['transition'])),
                template=dict(co.Counter(r['template_check'] for r in v if r['template_check'])),
                medians={k:st.median(float(r[k]) for r in v if r[k]!='') for k in ['A_e','shift','B_e','A_dmin','B_dmin','B_li_min','A_detour','A_host_rms','A_host_rms_max'] if any(r[k]!='' for r in v)})
    group={name:info([r for r in out if r['B_class']==name]) for name in sorted(n)}
    group['large_low']=info(low)
    group['all']=info(out)
    case=sorted([r for r in out if r['case']],key=lambda r:r['case'])
    mismatches=[{k:r[k] for k in ['dev_id','case','host','B_class','A_sign','A_e','B_e','shift','transition','B_dmin','A_detour','A_host_rms']} for r in low if r['template_check']=='outside']
    summary=dict(classes=group,counts=dict(n),profile_count=len(curves),matched_case_count=len(case),exceptions=mismatches,
            checks={k:dict(comparisons=len(x),max_difference=max(x)) for k,x in diffs.items()},
            rules="B low and large. New means |eA| < 0.15, persistent and reversal refer to signed A errors at or above that margin. A proposed O signature needs a positive shift above 0.20 eV with A inside tolerance. A proposed U signature needs all three A predictions low by at least 0.15 eV and eA at most -0.19 eV. These are post hoc descriptive checks, not classifiers or physical causes.")
    return {'dev_low_spread_physics.csv':csvout(out),'case_physics.csv':csvout(case),'dev_physics_summary.json':(json.dumps(summary,indent=2,allow_nan=False)+'\n').encode()}
def check(write=False):
    data=calc()
    for k,v in data.items():
        p=P/k
        if write:p.write_bytes(v)
        verify(p.read_bytes()==v,'output drift '+k)
    summary=json.loads(data['dev_physics_summary.json'])
    return summary
if __name__=='__main__':
    a=check('--write' in sys.argv)
    print('PASS. Development:',a['counts'],a['classes']['large_low']['transition'])
    print(a['checks'])
