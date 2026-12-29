"""Mutation tests on disposable data, with passing baselines and specific rejection reasons."""
from archive import *
from check_paper_bounds import numbers,paper,scope
import os,subprocess,tempfile,shutil,struct
live=Path(sys.argv[1]).resolve()
py=[sys.executable]+(['-O'] if not __debug__ else [])+['-B']
env=dict(os.environ,CASE='TD0-1')
count=0
def ok(label):
    global count
    count+=1
    print('rejected',label)
def reject(label,f,msg):
    try:f()
    except ValueError as ex:
        require(msg in str(ex),(label,msg,str(ex)))
        ok(label)
    else:raise ValueError('accepted '+label)
def run(cmd,cwd,data=b'',want=None):
    r=subprocess.run(cmd,cwd=cwd,env=env,input=data,capture_output=True)
    s=(r.stdout+r.stderr).decode(errors='replace')
    if want is None:require(r.returncode==0,s)
    else:require(r.returncode>0 and want in s, (cmd,want,s))
    return r
def changed(data,off,fmt,v):
    x=bytearray(data)
    struct.pack_into('<'+fmt,x,off,v)
    return bytes(x)
with tempfile.TemporaryDirectory() as tmp:
    t=Path(tmp)
    for f in ('start.dat','input.dat','td.json','nu.json','c5g7_pin_map.csv','c5g7_benchmark_spec.json'):
        shutil.copyfile(live/f,t/f)
    sample=(live/'spot.bin').read_bytes()
    size=8*27170
    start=(t/'start.dat').read_bytes()
    source=(t/'input.dat').read_bytes()
    for exe in ('check','sanitized'):
        cmd=[str(live/exe),'spot']
        run(cmd,t,sample)
        require((t/'envelope.csv').read_bytes()==b''.join((live/'envelope.csv').read_bytes().splitlines(True)[:2]),'baseline')
        for label,vector,reason in [
            ('negative state',changed(sample,size+8,'d',-1),'data range'),
            ('zero end precursor',changed(sample,len(sample)-8,'d',0),'data range'),
            ('NaN',changed(sample,size+8,'d',float('nan')),'data range'),
            ('infinite',changed(sample,size+8,'d',float('inf')),'data range'),
            ('wrong initial',changed(sample,0,'d',1),'start mismatch'),
            ('zero time',changed(sample,size,'q',0),'time'),
            ('missing switch',changed(sample,size,'q',unit+1),'time'),
            ('truncated pipe',sample[:-1],'truncated'),
            ('extra bytes',sample+b'X','trailing'),
            ('positive corrupted control',changed(sample,size+8,'d',1),'budget')]:
            run(cmd,t,vector,'REJECT '+reason);ok(exe+' '+label)
    for label,off,fmt,v,reason in [
        ('inverted bracket',0,'d',1,'q order'),
        ('root subsolution',24,'d',1,'root inequalities'),
        ('anchored bound',24+2*18690*8,'d',1,'root inequalities'),
        ('initial center',len(start)-8,'d',1,'start')]:
        (t/'start.dat').write_bytes(changed(start,off,fmt,v))
        run([str(live/'check'),'root'],t,want='REJECT '+reason);ok(label)
    (t/'start.dat').write_bytes(start)
    args=[os.environ['PYTHON'],*py[1:],str(root/'model/audit.py')]
    run(args,t)
    for label,off in [('speed',0),('observable',18690),('fission',2*18690),
                      ('delayed',4*18690),('total',12*18690+8),('scatter',13*18690+8),
                      ('inserted total',20*18690+8)]:
        (t/'input.dat').write_bytes(changed(source,off*8,'d',21))
        run(args,t,want='invalid input or numerical test');ok(label)
    (t/'input.dat').write_bytes(source)
    lean=t/'lean'
    shutil.copytree(root/'lean',lean)
    run(py+['audit.py'],lean)
    src=(lean/'Comparison.lean').read_text()
    for label,mut in [('placeholder',src+'\nexample : False := by sorry\n'),
                      ('assumption',src+'\naxiom bad : False\n'),
                      ('native',src.replace('by decide','by native_decide',1)),
                      ('swap',src.replace('theorem chaining','theorem switched')),
                      ('weakened',src.replace('x t i ≤ 0','x t i ≤ 1',1))]:
        (lean/'Comparison.lean').write_text(mut)
        run(py+['audit.py'],lean,want='ValueError:');ok(label)
    d=t/'archive'
    shutil.copytree(root/'archive',d)
    import archive
    archive.root=t
    (t/'model').mkdir()
    (t/'model/start.dat').write_bytes(start)
    data=audit()
    f=d/'TD0-1/envelope.csv'
    orig=f.read_bytes()
    rows=list(csv.reader(StringIO(orig.decode())))
    for label,col,delta in [('inflate high',6,1),('deflate high',6,-1),('raise low',5,1),('lower low',5,-1),
                            ('break adjacency',0,1),('alter budget',3,300),('ratio cap',4,17)]:
        r=[v[:] for v in rows]
        r[2][col]=str(int(r[2][col])+delta)
        f.write_text(''.join(','.join(v)+'\n' for v in r))
        reject(label,audit,'')
    f.write_bytes(orig)
    h=d/'TD0-1/pieces.sha256'
    h.write_text(h.read_text()[:-65])
    reject('short hash index',audit,'frames')
    archive.root=root
    blocks=numbers(data)
    s=(root/'paper/main.tex').read_text()
    paper(s,blocks)
    for name,value in blocks.items():
        altered=re.sub(r'[0-9]',lambda m:str((int(m[0])+1)%10),value,1)
        reject('printed '+name,lambda:paper(s.replace(value,altered),blocks),name)
    reject('scope',lambda:paper(s.replace(scope,'all 17 Phase I exercises'),blocks),scope)
require(count>=25,'coverage')
print('Tamper PASS',count,'optimization',sys.flags.optimize)
