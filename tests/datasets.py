"""Named data from different cells/settings through CLI, JSON-RPC and a PTY."""
import csv
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path
import numpy as np
import pexpect
import pyte

exe=Path(sys.argv[1]).resolve()

def command(root,*args,error=False):
    p=subprocess.run([exe,'xprep','a.csv','--meta','a.json',*args,'--json'],
                     cwd=root,text=True,capture_output=True)
    assert p.returncode==(2 if error else 0),(p.stderr,p.stdout[:1000])
    if not error:
        return json.loads(p.stdout)['reports'][0]

def terminal(d):
    p=pexpect.spawn(str(exe),['tui','a.csv','b.csv'],cwd=str(d),
                    encoding='utf-8',dimensions=(33,125),timeout=12)
    screen=pyte.Screen(125,33)
    stream=pyte.Stream(screen)
    def need(*terms):
        end=time.monotonic()+12
        while time.monotonic()<end:
            try:
                stream.feed(p.read_nonblocking(16384,timeout=.06))
            except pexpect.TIMEOUT:
                pass
            text='\n'.join(screen.display)
            if all(s in text for s in terms):
                return
        raise AssertionError((terms,text))
    try:
        need('Ariadne Do','[1/2]')
        p.send('9')
        need('a.csv','b.csv','Datasets','Primary    1')
        p.send('jnCalibrant\r')
        need('Calibrant','Dataset label updated')
        p.send(' k')
        need('Extra sets    1','Primary    1')
        p.send('y')
        need('Compared','[3/3]','dataset_correlations','CC_I','Calibrant')
        p.send('9k k')
        need('Extra sets    1','Primary    1')
        p.send('l')
        need('Merged','[4/4]','scales','I_scale','Calibrant')
        p.send('9p合并 1.csv\r')
        need('Wrote dataset','合并 1.csv')
        check(d/'合并 1.csv')
        p.send('x')
        need('View closed','[3/3]')
        assert (d/'合并 1.csv').is_file()
        p.send('z')
        need('Restored dataset','[4/4]')
        p.send('p合并 1.csv\r')
        need('cannot create new file')
        check(d/'合并 1.csv')
        p.send('9kkk\r')
        need('[1/4]','a.csv')
        p.send(':bravais\r')
        need('Completed','reduce','[5/5]')
        p.send('r')
        need('Recalculated')
        p.send('ereduced.json\r')
        need('Saved','reduced.json')
        rec=json.loads((d/'reduced.json').read_text())['reports'][0]
        assert rec['info']['command']=='reduce' and 'reduction' in rec['data']
        p.send('q')
        p.expect(pexpect.EOF)
        p.close()
        assert p.exitstatus==0
    finally:
        if p.isalive():p.terminate(force=True)

def check(file):
    table=list(csv.DictReader(file.open()))
    assert len(table)==len(h)
    for row in table:
        key=tuple(int(row[k])for k in 'hkl')
        assert abs(float(row['I'])-h[key])<1e-8
        assert abs(float(row['sigma'])-1/np.sqrt(2))<1e-8

with tempfile.TemporaryDirectory()as tmp:
    d=Path(tmp)/'project'
    d.mkdir()
    q=[10,12,14,90,90,90]
    h={(i,j,k):i**2+j**2*2+k+10 for i in range(1,6) for j in range(1,4) for k in range(1,3)}
    for name,k,cell,perm in [('a',1,q,[0,1,2]),('b',2,q,[0,1,2]),('c',3,[12,14,10,90,90,90],[1,2,0])]:
        (d/(name+'.json')).write_text(json.dumps({'cell':cell,'sg':'P 1'}))
        (d/(name+'.csv')).write_text('h,k,l,I,sigma,batch\n'+''.join(
            ','.join(str(key[x])for x in perm)+f',{v*k},{k},1\n' for key,v in h.items()))
    source={'path':'c.csv','meta':'c.json','label':'cyclic'}
    command(d,'--combine',json.dumps(source),error=True)
    source['reindex']='0,0,1,1,0,0,0,1,0'
    r=command(d,'--correlate',json.dumps(source))
    row=r['data']['dataset_correlations'][0]
    assert row['common']==30 and abs(row['CC_I']-1)<1e-12 and abs(row['least_squares_right_to_left']-1/3)<1e-12
    assert row['label']=='cyclic'
    r=command(d,'--merge','--combine',json.dumps(source))
    assert r['metrics']['export_rows']==30
    assert abs(r['data']['scales'][0]['I_scale']-1/3)<1e-11
    assert r['data']['additional_datasets'][0]['source']==source

    outside=Path(tmp)/'other.json'
    outside.write_text((d/'c.json').read_text())
    def call(p,op,par,i):
        p.stdin.write(json.dumps(dict(jsonrpc='2.0',id=i,method=op,params=par))+'\n')
        p.stdin.flush()
        return json.loads(p.stdout.readline())['result']
    with subprocess.Popen([exe,'mcp','--root',d],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)as p:
        call(p,'initialize',dict(protocolVersion='2025-06-18',clientInfo=dict(name='datasets',version='1'),capabilities={}),1)
        p.stdin.write('{"jsonrpc":"2.0","method":"notifications/initialized"}\n')
        reduction=call(p,'tools/call',dict(name='ariadne_reduce',arguments=dict(path='a.csv',meta='a.json')),12)
        assert not reduction['isError'] and 'reduction' in str(reduction),str(reduction)[:500]
        for i,extra in enumerate([{},dict(meta='../other.json'),dict(hkl='../other.json'),dict(path='../other.json'),dict(unknown=True)],2):
            val=call(p,'tools/call',dict(name='ariadne_xprep',arguments=dict(path='a.csv',meta='a.json',correlate=[dict(source,**extra)])),i)
            assert val['isError']==bool(extra),str(val)[:600]
            if not extra:
                assert val['structuredContent']['reports'][0]['data']['dataset_correlations'][0]['common']==30
        p.stdin.close()
    terminal(d)
    print('Calibrated sources, cyclic reindexing, nested MCP paths, TUI compare/merge, CSV and undo passed')

