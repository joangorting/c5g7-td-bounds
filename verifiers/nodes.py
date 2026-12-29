"""Exact bounds on interpolation constants, using Bernstein products in integer arithmetic."""
from math import comb,cos,pi,prod
from fractions import Fraction as Q
def product(nodes,a,b):
    # Bernstein coefficients multiplied by binomial factors
    p=[1]
    for x in nodes:
        p=[(a-x)*v+(b-x)*u for u,v in zip([0]+p,p+[0])]
    return [Q(c,comb(len(nodes),j)) for j,c in enumerate(p)]
print('static const vector<vector<int>> nodes = {')
for n in [8,10,12,14,16,18]:
    xs=[round(128*(1-cos(pi*i/(n-1)))) for i in range(n)]
    L=P=0
    for a,b in zip(xs,xs[1:]):
        z=[Q(0)]*n
        for x in xs:
            ys=[y for y in xs if y!=x]
            den=prod(x-y for y in ys)
            z=[u+abs(v/den) for u,v in zip(z,product(ys,a,b))]
        L=max(L,max(z))
        P=max(P,max(map(abs,product(xs,a,b)))/64**n)
    if L>4 or P>10:raise ValueError((n,str(L),str(P)))
    print('{'+','.join(map(str,xs))+'}, // Lebesgue <= 4, product <= 10/4^n')
print('};')
