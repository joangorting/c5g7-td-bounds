"""Recompute exact summaries and validate the archive separately from replay."""
from pathlib import Path
from hashlib import sha256
from io import StringIO
from decimal import Decimal
import csv,sys,re
root=Path(__file__).resolve().parents[1]
cases=[f'TD{f}-{i}' for f,n in enumerate([5,5,3,4]) for i in range(1,n+1)]
unit=10**12
def require(ok,where):
    if not ok: raise ValueError(where)
def digest(p):
    return sha256(p.read_bytes()).hexdigest()
def ceilings(x,y):
    return (x+y-1)//y
def parse(file):
    rows=csv.reader(StringIO(file.read_text()))
    header='a_ps,b_ps,eps_up_1e15,B_up_1e15,ratio_up_1e12'+''.join(f',lo{i}_1e12,hi{i}_1e12' for i in range(6))
    require(next(rows)==header.split(','),'schema')
    result=[]
    prev=B=0
    mx=unit
    for line in rows:
        require(len(line)==17 and all(re.fullmatch('[0-9]{1,15}',x) for x in line),'integer schema')
        a,b,e,c,q,*v=map(int,line)
        require(prev==a<b<=next(t*unit for t in (1,2,10) if t*unit>a),'partition')
        require(B<=c and -1<=c-B-e<=1 and c<5*10**12,'budget')
        if a:
            lo,hi=result[-1][-2:]
            require(lo<=v[1] and v[0]<=hi,'switch or continuity')
        else: require(v[0]<=unit<=v[1],'initial')
        for l,h in zip(v[::2],v[1::2]):
            require(0<l<=h and 100*h<=101*l,'paired quotient')
            mx=max(mx,ceilings(h*unit,l))
        require(mx<=q<=mx+1 and q<=101*unit//100,'tightness')
        prev,B=b,c
        result.append([a,b,e,c,q,*v])
    require(prev==10*unit,'terminal')
    return result
def extrema(rows):
    # Every (lo,hi) encloses a Bernstein control, endpoint values are attained.
    ends=[(0,*rows[0][5:7])]+[(r[1],*r[-2:]) for r in rows]+[(r[0],*r[5:7]) for r in rows]
    low=min(ends,key=lambda e:e[2])
    high=max(ends,key=lambda e:e[1])
    return [min(min(r[5::2]) for r in rows), low[2],low[0],high[1],
            max(max(r[6::2]) for r in rows),high[0]]
def resources(p):
    s=p.read_text()
    return re.search(r'([0-9.]+) real\s',s)[1],int(re.search(r'(\d+)  maximum resident',s)[1])
def check(d):
    rows=parse(d/'envelope.csv')
    hashes=(d/'pieces.sha256').read_text().splitlines()
    require(len(hashes)==len(rows)+1 and all(re.fullmatch('[0-9a-f]{64}',s) for s in hashes),'frames')
    require(hashes[0]==sha256((root/'model/start.dat').read_bytes()[-27170*8:]).hexdigest(),'initial hash')
    q=rows[-1][4]
    require(f'PASS pieces {len(rows)} max_ratio_e12 {q} seconds ' in (d/'check.log').read_text(),'C++ receipt')
    require(f'SPOT pieces 1 max_ratio_e12 {rows[0][4]} seconds ' in (d/'asan.log').read_text(),'spot receipt')
    require('Arb PASS '+('first' if d.name.startswith('TD0') else 'hold')+' 6 vectors' in (d/'arb.log').read_text(),'Arb receipt')
    seconds,ram=resources(d/'check.time')
    solve,pram=resources(d/'solve.time')
    asan,aram=resources(d/'asan.time')
    arb,bram=resources(d/'arb.log')
    require(max(pram+ram,aram,bram)<10**9,'rss')
    one=next(r for r in rows if r[1]==unit)
    return [len(rows),q,*one[-2:],seconds,solve,asan,arb,ram+pram,aram,bram,digest(d/'envelope.csv'),digest(d/'pieces.sha256')],extrema(rows)
def audit(write=False):
    a=root/'archive'
    data={c:check(a/c) for c in cases}
    require('Arb PASS root 4 vectors' in (a/'initial.log').read_text(),'root')
    for j,(name,header) in enumerate([
        ('results','case,pieces,ratio_up_1e12,p1_lo_1e12,p1_hi_1e12,checker_s,solver_s,asan_s,arb_s,pair_bytes,asan_bytes,arb_bytes,envelope_sha256,stream_index_sha256'),
        ('extrema','case,min_lo_1e12,min_hi_1e12,witness_min_ps,max_lo_1e12,max_hi_1e12,witness_max_ps')]):
        body=header+'\n'+''.join(','.join(map(str,[c,*v[j]]))+'\n' for c,v in data.items())
        p=a/(name+'.csv')
        if write:p.write_text(body)
        require(body==p.read_text(),name)
    return data
if __name__=='__main__':
    data=audit(sys.argv[1:]==['--generate'])
    print('Archive PASS',len(data),'cases',sum(v[0][0] for v in data.values()),'pieces')
