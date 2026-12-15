"""Case crosswalk and descriptive comparisons. No fitting and no test-event inputs."""
from pathlib import Path
from analyze_dev_mechanisms import check,rows,verify
from statistics import median
import json,sys
def result():
    summary=check()
    dev=rows('dev_low_spread_physics.csv')
    cases=rows('case_physics.csv')
    low=[r for r in dev if r['B_L']=='1']
    large=[r for r in low if r['B_Z']=='1']
    def select(key):return [r for r in dev if r['B_class']==key]
    def describe(s):
        out=dict(n=len(s),groups=len(set(r['host'] for r in s)),ambiguity=sum(r['endpoint']=='1' or r['winding']=='1' for r in s),
            endpoint_peak=sum(r['A_peak_at_endpoint']=='1' for r in s),
            positive_shifts=sum(float(r['shift'])>1.e-12 for r in s),
            negative_shifts=sum(float(r['shift'])< -1.e-12 for r in s),
            over_200meV=sum(float(r['shift'])>.20 for r in s),
            archive_below_tol=sum(r['A_Z']=='0' for r in s),
            common_U_A=sum(r['A_sign']=='U' for r in s),
            common_O_A=sum(r['A_sign']=='O' for r in s),
            all_three_increase=sum(all(float(r['B_'+m])>float(r['A_'+m])+1e-12 for m in ['mp','omat','chgnet']) for r in s),
            b_li_closer=sum(float(r['B_li_min'])<float(r['A_li_min'])-1e-8 for r in s),
            b_short=sum(float(r['B_dmin'])<1.0 for r in s),nA5=sum(r['nA']=='5' for r in s))
        for k in ['A_dmin','B_dmin','A_li_min','B_li_min','A_detour','A_host_rms','A_host_rms_max','A_e','B_e','shift','A_gate_delta']:
            vals=[float(r[k]) for r in s if r[k] and r[k].lower()!='nan']
            if vals:out[k]=dict(n=len(vals),min=min(vals),median=median(vals),max=max(vals))
        return out
    groups={'all_low':low,'low_large':large,'low_within':select('within'),'low_O':select('O'),'low_U':select('U'),'higher':select('higher'),
            'P01-P04':[r for r in cases if r['case'] in ['P01','P02','P03','P04']],
            'C':[r for r in cases if r['case'].startswith('C')]}
    verify(len(cases)==23 and len(dev)==168,'case inventory')
    severe={r['event_id'] for r in dev if float(r['B_dmin'])<1.0}
    verify(severe=={r['event_id'] for r in groups['C']},'contact selection')
    for r in cases:
        m=int(r['case'][1:])
        if r['case'].startswith('P') and m<=7:verify(r['B_class']==('O' if m<=4 else 'U'),'case signs')
    return {k:describe(v) for k,v in groups.items()}

if __name__=='__main__':
    res=result()
    path=Path('evidence/dev_diagnostics.json')
    if '--write' in sys.argv:path.write_text(json.dumps(res,indent=2,allow_nan=False)+'\n',encoding='utf8')
    verify(res==json.loads(path.read_bytes()),'diagnostic table drift')
    for k in ['low_O','low_U','low_within','C']:
        a=res[k]
        print(k,'events',a['n'],'groups',a['groups'],'within tolerance on A',a['archive_below_tol'],'positive shifts >0.2',a['over_200meV'],'sub-angstrom',a['b_short'])
