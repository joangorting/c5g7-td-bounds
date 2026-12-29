"""Variable-step backward differences followed by local quintic interpolation."""
from cases import *
from kinetics import *
from basis import bern
import struct
def mesh(stage):
    end=(1 if stage<2 else 8)*10**12
    a=0
    yield a
    while a<end:
        s=a*1e-12
        h=(0.14 if stage<2 else 0.095)*(s+2e-7)
        if stage==2: h=min(h,.095)
        else:
            steep = (0.10 if family==3 else .15) * (.1/peak)
            if banks in [(3,),(4,)]: steep*=3
            f=s if stage==0 else 1-s
            h=min(h,0.010*(steep+f),.025)
        step=round(h*1e12)
        a=min(end,a+step)
        if end-a<step*.4:a=end
        yield a

def solve(c,y,stage,grid):
    history=[y]
    yield y
    for i,b in enumerate(grid[1:],1):
        frac=peak*(b*1e-12 if stage==0 else 1-b*1e-12 if stage==1 else 0)
        if stage!=2 or i==1:c.set(banks,frac)
        h=(b-grid[i-1])*1e-12
        d=min(i,5)
        tau=(np.array(grid[i-d:i+1][::-1])-b)/(b-grid[i-1])
        w=np.linalg.solve(np.vander(tau,increasing=True).T,np.eye(d+1)[1])/h
        z=-w[1:] @ np.array(history[-d:][::-1])
        m=len(history)
        points=(np.array(grid[i-m:i])-b)/(b-grid[i-1])
        u=np.linalg.solve(np.vander(points,increasing=True).T,np.eye(m)[0])
        guess=y[:c.nx]+u @ (np.array(history)[:,:c.nx]-y[:c.nx])
        y=shift(c,w[0])(z,guess,atol=2e-17,rtol=1e-9)
        history=(history+[y])[-6:]
        yield y

def pieces(c,y,stage):
    grid=list(mesh(stage))
    data=iter(solve(c,y,stage,grid))
    block=np.array([next(data) for _ in range(6)])
    offset=0
    for i,(a,b) in enumerate(zip(grid,grid[1:])):
        if i>offset+2 and offset+6<len(grid):
            offset+=1
            block=np.vstack([block[1:],next(data)])
        nodes=(np.array(grid[offset:offset+6])-a)/(b-a)
        j=i-offset
        Y=block[j]+np.linalg.inv(bern(5,nodes))[1:] @ (block-block[j])
        Y[-1]=block[j+1]
        yield a,b,Y

def run():
    c=start(1)
    y=np.fromfile('start.dat')[-27170:]
    pipe=os.fdopen(3,'wb') if sys.argv[1]!='-' else None
    if pipe:pipe.write(y.tobytes())
    for stage in range(3):
        budget=worst=0
        for i,(a,b,Y) in enumerate(pieces(c,y,stage)):
            if pipe:pipe.write(struct.pack('<q',stage*10**12+b)+Y.tobytes())
            if not pipe:
                z=np.vstack([y,Y])
                for s in [0,.5,1]:
                    f=peak*(((a+(b-a)*s)*1e-12) if not stage else 1-((a+(b-a)*s)*1e-12) if stage==1 else 0)
                    c.set(banks,f)
                    x=bern(5,s)@z
                    v=5*bern(4,s)@np.diff(z,axis=0)
                    err=abs(((b-a)*1e-12*action(c,x)-v)/x).max()
                    worst=max(worst,err)
                    budget+=err
            y=Y[-1].copy()
            if i%20==0 or b%10**12==0:
                print(stage,i,b,c.p@y[:c.nx],worst,budget,time.monotonic()-t,flush=True)
                worst=0
if __name__=='__main__':run()
