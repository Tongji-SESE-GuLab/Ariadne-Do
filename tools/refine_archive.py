"""Replay archive structures from raw signed HKL intensities and active records.

No external service or FCF comparison enters a fit. The archive coordinates are
starting models. Treat these as reproducibility tests, not de novo solutions.
"""
import argparse
import json
import re
from pathlib import Path
import statistics
import subprocess
import tempfile
import time

def number(body, tag):
    m=re.search(r'^\s*_'+re.escape(tag)+r'\s+([+-]?(?:\d+(?:\.\d*)?|\.\d+))',body,re.I|re.M)
    return float(m[1]) if m else None

def load(p):
    return json.loads(p.read_bytes())

def evaluate(options, case, root):
    c=case.read_text(errors='replace')
    ref={tag:number(c,'refine_ls_'+key) for tag,key in [
        ('parameters','number_parameters'),('reflections','number_reflns'),('R1_gt','R_factor_gt'),
        ('R1_all','R_factor_all'),('wR2','wR_factor_ref'),('S','goodness_of_fit_ref'),('extinction','extinction_coef')]}
    record={'case':case.stem,'reference':ref}
    job=root/case.stem
    cmd=[options.exe,'refine',case,'--shelx-controls','--shelx-reduction','--joint-weights','reported',
        '--backend',options.backend,'--out-dir',job,'--json','--fail-on','none']
    try:
        t=time.perf_counter()
        r=subprocess.run(cmd,capture_output=True,timeout=options.timeout)
        record['elapsed_s']=round(time.perf_counter()-t,5)
        if r.returncode or not r.stdout:
            raise RuntimeError((r.stderr[:250] or r.stdout[:650]).decode(errors='replace'))
        report=json.loads(r.stdout)['reports'][0]
        if report['error']:raise RuntimeError(report['findings'][-1]['message'])
        a=load(job/'agent.json')
        metrics=report['data']['calculation']['summary']
        n_origin=sum(int(m[1]) for s in metrics['warnings']if (m:=re.search(r'Continuous origin fixed.*\((\d+) modes\)',s)))
        q=metrics.get('intensity_correction',{})
        result=dict(parameters=a['parameters'],reflections=a['role_counts']['work'],R1_gt=a['R1_gt'],
                    R1_all=a['R1_work'],wR2=a['weighting']['wR2'],S=a['weighting']['GooF'],
                    extinction=q['values'][0] if q.get('type')=='extinction'else None)
        treatment=report['data']['measurement_treatment']
        record.update(converged=a['converged'],full_rank=a['parameters']==a['rank'],
                      gauge_directions_removed=n_origin,rank=a['rank'],fit=result,
                      input_rows=treatment['input_rows'],systematic_or_unusable=treatment['skipped_groups'],
                      unmatched_omit=treatment.get('unmatched_omit_indices'),excluded=a['role_counts'].get('excluded',0),threshold_replaced=treatment['threshold_replaced'],
                      solvent=metrics.get('solvent_factors'),review=a['review_flags'],
                      control_review=report['data']['shelx_translation']['review'],
                      delta={k:result[k]-ref[k] for k in ref if result[k]!=None and ref[k]!=None},
                      parameter_count_with_origin=result['parameters']+n_origin,
                      validation=a['validation_counts'],backend=a['backend'])
        record["reflection_counts"]=a.get("reflection_counts")
        record["reflection_import"]=treatment.get("reflection_import")
        if options.check_lineage:
            detail=a.get("reflection_counts") or {}
            lines=c.splitlines()
            if detail.get("cif_line"):
                assert '_refine_ls_number_reflns' in lines[detail['cif_line']-1].lower() and ref['reflections']==detail['cif']
            for row in detail.get('res_R1',[]):
                line=lines[row['line']-1]
                assert re.search(r'\bfor\s+all\s+'+str(row['reflections'])+r'\s+data\s*$',line,re.I),line
            probe=subprocess.run([options.exe,'evidence',job,'--topic','observations','--top','5','--json','--fail-on','none'],capture_output=True,timeout=20,check=True)
            rows=json.loads(probe.stdout)['reports'][0]['data']['observation_evidence']
            for item in rows:
                for reading in item['measurement_history']['sources']:
                    l=lines[reading['source_line']-1]
                    h=[int(l[i:i+4])for i in (0,4,8)]
                    raw=reading.get('original',reading)
                    assert h==raw['hkl'],(h,reading)
                    if 'original' in reading:
                        record['transformed_rows']=record.get('transformed_rows',0)+1
                    for i,k in [(12,'intensity'),(20,'sigma')]:
                        assert abs(float(l[i:i+8])-raw[k])<.000001,(l,reading)
            record['traced_rows']=sum(len(x['measurement_history']['sources'])for x in rows)
        print(case.stem,a['converged'],a['rank'],a['parameters'],n_origin,record['delta'].get('reflections'),
              *['%+.6f'%record['delta'][k] for k in ['R1_gt','wR2']],flush=True)
    except Exception as e:
        record['error']=str(e).replace(str(options.exe),'ariadne-do').replace(str(options.inputs),'inputs').replace(str(root),'jobs')[:700]
        print(case.stem,record['error'][:220],flush=True)
    return record

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe',type=Path)
    p.add_argument('--inputs',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--backend',default='cpu')
    p.add_argument('--timeout',default=300,type=int)
    p.add_argument('--check-lineage',action='store_true')
    p.add_argument('--cases',nargs='*',default=[])
    args=p.parse_args()
    cases=[f for f in sorted(args.inputs.glob('*.cif')) if (not args.cases or f.stem in args.cases) and
           '_shelx_hkl_file' in (s:=f.read_text(errors='replace').lower()) and '_shelx_res_file' in s]
    if not cases:raise ValueError('No archive cases found')
    records=[]
    for f in cases:
        with tempfile.TemporaryDirectory()as t:
            records.append(evaluate(args,f,Path(t)))
    ok=[s for s in records if 'error'not in s]
    stats=dict(total=len(records),completed=len(ok),converged=sum(s['converged']for s in ok),
               full_rank=sum(s['full_rank']for s in ok),matched_work=sum(s['delta'].get('reflections')==0 for s in ok),
               matched_log=sum(any(v['reflections']==s['fit']['reflections']for v in (s.get('reflection_counts') or {}).get('res_R1',[]))for s in ok),
               with_log=sum(bool((s.get('reflection_counts') or {}).get('res_R1'))for s in ok),
               conflicting_deposit=sum(bool((s.get('reflection_counts') or {}).get('inconsistent_deposit'))for s in ok),
               matching_free_parameters=sum(s['delta'].get('parameters')==0 for s in ok),
               matching_with_origin=sum(s['parameter_count_with_origin']==s['reference']['parameters']for s in ok),
               traced_rows=sum(s.get('traced_rows',0)for s in ok))
    for key in ('R1_gt','R1_all','wR2','S'):
        diffs=[abs(s['delta'][key])for s in ok if key in s['delta']]
        if diffs:stats[key]=dict(median_abs=statistics.median(diffs),max_abs=max(diffs),n=len(diffs))
    print(json.dumps(stats,indent=2))
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(dict(method='Published starting coordinates, raw embedded HKL, active numerical controls and reported WGHT, no archive FCF in optimization',statistics=stats,records=records),indent=2)+'\n')
    if len(ok)!=len(records):raise SystemExit(1)
if __name__=='__main__':main()
