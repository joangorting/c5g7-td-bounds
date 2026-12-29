from cases import *
from moc import *
c = Core(1)
c.data(True)
c.pr = c.chi-c.de.sum(axis=2)
with open("input.dat","wb") as file:
    for z in [c.vel,c.p,c.ns,c.pr,c.de,c.lam]:
        z.tofile(file)
    for frac in [0,peak,peak/2]:
        c.set(banks,frac)
        c.s.tofile(file)
        c.S.tofile(file)
