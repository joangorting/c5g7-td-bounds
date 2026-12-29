"""Use only right half-plane frequencies at 1 microsecond to avoid amplifying attenuation."""
from flight import *
import math

def fourier(t0, flight):
    c.set(3, 0.1)
    dq = c.scat(x) - sc0
    partial = []
    acc = 0.
    for j in range(46):
        z = 9.2 + 1j*np.pi*j
        s = z/t0
        sa = np.ascontiguousarray(c.s + (s/c.vel if flight else 0j))
        rhs = np.zeros_like(x,complex)
        fl.prepare(*[ptr(a) for a in [sa,s0,c.s,q0,dq,rhs]])
        ch = c.pr + np.einsum('ijk,k->ij',c.de,c.lam/(s+c.lam))
        D = 1. if flight else (c.s/(c.s+s/c.vel)).ravel()
        def mv(y):
            Q = c.scat(y) + ch*(c.q*c.src(y))[:,None]
            q = np.ascontiguousarray(Q/sa)
            a = np.empty_like(q)
            fl.sweep(ptr(q),ptr(a))
            return y - D*((Q-a)/sa).ravel()
        op = LinearOperator((c.nx,)*2,mv,dtype=complex)
        y,info = gmres(op,D*rhs,restart=80,rtol=2e-12,maxiter=4)
        if not (info == 0): raise ValueError("invalid input or numerical test")
        acc += (0.5 if j==0 else (-1)**j)*((c.p@y)/z).real
        partial.append(acc)
        if j in [30,45]:
            m=15 if j==30 else 20
            val = 1+np.exp(9.2)*sum(math.comb(m,i)*partial[j-m+i] for i in range(m+1))/2**m
            print('P',t0,flight,j+1,m,val,time.monotonic()-t,flush=True)

for branch in [True,False]:
    fourier(1.e-6,branch)
