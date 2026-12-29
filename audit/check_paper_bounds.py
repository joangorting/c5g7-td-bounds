"""Recompute every designated numeric block and compare printed decimal strings."""
from archive import *
from fractions import Fraction
from figures import histories,ladder
import struct,json,subprocess,tempfile,shutil
D=Decimal
def exact(z):
    return f'{z//unit}.{z%unit:012d}'
def table(rows):
    return '\n'.join(' & '.join(map(str,row))+r' \\' for row in rows)
def read(path):
    with (root/path).open() as f:return list(csv.DictReader(f))
def numbers(data):
    ql,qh=map(Fraction,struct.unpack('<dd',(root/'model/start.dat').read_bytes()[:16]))
    k=[unit//qh,-(-unit//ql)]
    ref=json.loads((root/'model/c5g7_benchmark_spec.json').read_text(),parse_float=D)['mcnp_reference']['k_eff']
    require(ref==D('1.18655'),'MCNP')
    require(1-Fraction(1,qh)/Fraction(ref)<Fraction(5,1000),'eigenvalue')
    peak=max(v[0][1] for v in data.values())
    macros={'Klow':exact(k[0]),'Khigh':exact(k[1]),'MCNP':str(ref),
            'Kdiff':f'{100*(1-D(sum(k))/(2*unit*ref)):.3f}',
            'MaxRatio':exact(peak),'TotalPieces':sum(v[0][0] for v in data.values()),
            'PeakPair':f'{D(max(v[0][8] for v in data.values()))/10**6:.3f}'}
    result=[];timing=[];bounds=[]
    for c,(m,ex) in data.items():
        result.append([c,m[0],exact(m[1]),exact(m[2]),exact(m[3])])
        timing.append([c,*m[4:8],f'{D(m[8])/10**6:.2f}'])
        bounds.append([c,*[exact(ex[i]) for i in [0,1,3,4]]])
    ladderrows=[]
    for row in read('study/refinement.csv'):
        if row['time_s']!='1.0':continue
        vs=[D(row['M'+str(i)]) for i in range(1,5)]
        gap=100*abs(vs[2]/vs[3]-1)
        require(gap<1,'refinement')
        ladderrows.append([row['case'],*[f'{x:.6f}' for x in vs],f'{gap:.3f}'])
        if row['case']=='TD0-2':macros['ModelGap']=f'{100*abs(vs[0]/vs[3]-1):.2f}'
    static=[]
    for row in read('study/static.csv')[:5]:
        static.append([row['model'].upper() if row['model']!='sparse_S2' else '$S_2$',
                       f"{D(row['k0']):.6f}",*[f"{D(row['k'+b]):.6f} / "+'$'+f"{D(row['rho'+b+'_pcm']):.1f}$" for b in '134']])
    compare=[]
    for row in read('literature/readings.csv'):
        c=row['case']
        old=next(x for x in read('study/s2_diagnostic.csv') if x['case']==c and x['time_s']=='1.0')
        s=(D(old['power_lo'])+D(old['power_hi']))/2
        p=D(sum(data[c][0][2:4]))/(2*unit)
        compare.append([c,f'{s:.4f}',f'{p:.4f}',row['SUHAM'] or '--',row['Rattlesnake'] or '--'])
    diag={}
    for l in (root/'study/flight.log').read_text().splitlines():
        if l.startswith('P 3 '):
            _,bank,t,n,b,v,*_=l.split()
            diag[t,b]=f'{D(v):.6f}'
    for l in (root/'study/short_flight.log').read_text().splitlines():
        if l.startswith('P 1e-06 ') and ' 46 ' in l:
            z=l.split();diag[z[1],z[2]]=f'{D(z[5]):.6f}'
    flight=[[s,diag[t,'False'],diag[t,'True']] for t,s in [('1e-06',r'$1\,\mu$s'),('0.001','1 ms'),('1.0','1 s')]]
    return {'metrics':'\n'.join('\\newcommand{\\'+x+'}{'+str(y)+'}' for x,y in macros.items()),
            'results':table(result),'extrema':table(bounds),'timing':table(timing),'ladder':table(ladderrows),
            'static':table(static),'comparison':table(compare),'flight':table(flight)}
scope='all 17 two-dimensional exercises of OECD/NEA C5G7-TD Phase I, Part A'
model='reflected 1,056-fuel-pin quarter-core'
def prose(s):
    for phrase in [scope,model,'M1 collision-probability semi-discrete Metzler ODE','to our knowledge','finite-flight','diffusion','AI-assisted']:
        require(phrase in s,phrase)
    require(not re.search(r'world.first|all 17 Phase I|Lean.verified C5G7|certified PDE|full.core',s,re.I),'excessive claim')
def paper(s,blocks,generate=False):
    for name,val in blocks.items():
        start='% BEGIN '+name+'\n';end='\n% END '+name
        require(s.count(start)==1 and s.count(end)==1,name)
        left,r=s.split(start)
        printed,right=r.split(end)
        if generate:s=left+start+val+end+right
        else:require(val==printed,'printed '+name)
    require(s.count(r'\begin{tabular')==7 and s.count(r'\end{tabular')==7,'table inventory')
    prose(s)
    return s
if __name__=='__main__':
    data=audit()
    tex=root/'paper/main.tex'
    if sys.argv[1:]==['--generate']:
        tex.write_text(paper(tex.read_text(),numbers(data),True))
    paper(tex.read_text(),numbers(data))
    prose((root/'README.md').read_text())
    for name,fn in [('histories',histories),('ladder',ladder)]:
        require((root/f'paper/{name}.pdf').read_bytes()==fn(),name)
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)/'study'
        shutil.copytree(root/'study',d)
        subprocess.run([sys.executable,'-O','-B','summarize.py'],cwd=d,stdout=subprocess.DEVNULL,check=True)
        for key in ['static.csv','refinement.csv','fv.csv']:
            require((d/key).read_bytes()==(root/'study'/key).read_bytes(),key)
    print('PASS 7 numeric table bodies, macros, vector plots, scope markers and study logs')
