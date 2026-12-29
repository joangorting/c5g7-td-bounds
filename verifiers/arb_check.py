"""Independent ball evaluation of all four root tests or a complete constant piece.
Inputs are binary64 dyadics, including the checker-exported characteristic factors.
No generator code, NumPy or scalar floating point decision is used here.
"""
from flint import arb, ctx
from pathlib import Path
from hashlib import sha256
import struct, subprocess, sys, csv
ctx.prec=128
N=18690
n=N+8480
def require(ok,msg):
    if not ok: raise ValueError(msg)
def read(file,count):
    return [arb(x) for x in struct.unpack('<%dd'%count,file.read(8*count))]
def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))
def power(y):
    return dot(weights,y[:N])
def prod(y,q):
    return [q*dot(ns[k:k+7],y[k:k+7]) for k in range(0,N,7)]
def positive(y):
    require(all(x>0 for x in y),'positivity')
with open('start.dat','rb') as f:
    ql,qh,anchor=read(f,3)
    tests=[read(f,N) for _ in range(4)]
    init=read(f,n)
    require(not f.read(1) and 0<ql<qh<1 and anchor>0,'start')
    for v in tests+[init]:positive(v)
root=sys.argv[1]=='root'
hold=sys.argv[1]=='hold'
level=0 if root or hold else 1
with open('input.dat','rb') as f:
    vel,weights,ns,pr=[read(f,N) for _ in range(4)]
    de=read(f,8*N)
    lam=read(f,8)
    f.seek(level*8*N*8,1)
    st=read(f,N)
    S=read(f,7*N)
for z in [st,lam,vel]:positive(z)
for z in [de,weights,ns,pr,S]:require(all(x>=0 for x in z),'material')
fiss=[any(v>0 for v in ns[k:k+7]) for k in range(0,N,7)]
require(sum(fiss)==1060,'fissile regions')
def extended(z,q):
    return z+[p for p,active in zip(prod(z,q),fiss) if active for _ in range(8)]
lo,hi=extended(tests[2],ql),extended(tests[3],qh)
e=max(max((u-z)/z,(z-l)/z) for l,z,u in zip(lo,init,hi,strict=True))
require(e<arb(1316)/10**10 and all(0<l<=h for l,h in zip(lo,hi)),'initial box')
if root:
    states=tests
else:
    data=Path('hold.bin' if hold else 'spot.bin').read_bytes()
    split=(8+5*8*n) if hold else 8*n
    a=2*10**12 if hold else 0
    b=struct.unpack_from('<q',data,split)[0]
    with open('envelope.csv') as file:
        rows=[list(map(int,r)) for r in list(csv.reader(file))[1:]]
    index=next(i for i,row in enumerate(rows) if row[:2]==[a,b])
    hashes=Path('pieces.sha256').read_text().splitlines()
    for i,chunk in enumerate([data[:split],data[split:]]):
        require(sha256(chunk).hexdigest()==hashes[index+i],'piece hash')
    states=[[arb(v) for v in struct.unpack_from('<%dd'%n,data,split-8*n+i*8*n+(8 if i else 0))] for i in range(6)]
    for y in states:positive(y)
    if not hold:require(states[0]==init,'initial sharing')
    row=rows[index]
    eps=arb(row[2])/10**15
    h=arb(b-a)/10**12
    # Reconstruct the outward power factors with the actual ball initial radius.
    # B is rounded up on export, so allow its one-unit quantization here.
    budget=arb(max(0,row[3]-1))/10**15
    fac=(1-e)*(1-budget)/(1+e)
    for i,y in enumerate(states):
        p=power(y)/power(init)*10**12
        require(row[5+2*i]<=p*fac and p/fac<=row[6+2*i],'power')
src=[]
results=[]
for j,y in enumerate(states):
    q=(qh if j%2 else ql) if root else ql.union(qh)
    u=prod(y,q)
    if root and j>=2:u[0]=anchor
    Q=[]
    out=[arb(0)]*N
    p=N
    for r,w in enumerate(u):
        k=7*r
        if fiss[r]:
            z=[w]*8 if root else y[p:p+8]
            p+=8
            if not root:out.extend(l*(w-t) for l,t in zip(lam,z))
        for g in range(k,k+7):
            v=pr[g]*w+dot(S[7*g:7*g+7],y[k:k+7])
            if fiss[r]:v+=dot(de[8*g:8*g+8],z)
            Q.append(v/st[g])
    src.append(Q)
    results.append(out)
# Process one polar track at a time in both directions. Share only pinned data.
proc=subprocess.Popen(['./check','factors'],stdout=subprocess.PIPE)
stream=proc.stdout
require(stream.readline().startswith(b'Built model'),'factor header')
for phase in range(level+1):
    for track in range(2636):
        size=struct.unpack('<Q',stream.read(8))[0]
        require(0<size<=1024,'count')
        block=stream.read(228*size)
        if phase!=level:continue
        seg=[(k,list(map(arb,v))) for k,*v in struct.iter_unpack('<i28d',block)]
        for direction in (seg,seg[::-1]):
            rays=[[arb(0)]*7 for _ in states]
            for k,v in direction:
                for g in range(7):
                    E,O,A,C=v[g],v[g+7],v[g+14],v[g+21]
                    i=k+g
                    for ray,Q,out in zip(rays,src,results):
                        incoming=ray[g]
                        out[i]=out[i]+A*incoming+C*Q[i]
                        ray[g]=E*incoming+O*Q[i]
while stream.read(1024**2):pass
require(proc.wait()==0,'factor stream')
for j,(z,y) in enumerate(zip(results,states)):
    if root:
        require(all((x<t if j in (0,3) else x>t) for x,t in zip(z,y)),'critical inequalities')
    else:
        for i,x in enumerate(z):
            v=(x-y[i])*st[i]*vel[i] if i<N else x
            r=h*v
            if j:r+=j*(states[j-1][i]-y[i])
            if j<5:r+=(5-j)*(y[i]-states[j+1][i])
            require(abs(r)<eps*y[i],('residual',i,j,r,eps*y[i]))
print('Arb PASS',sys.argv[1],len(states),'vectors')
