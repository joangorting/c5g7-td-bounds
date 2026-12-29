"""Small deterministic vector plots. Coordinates are illustrative only."""
import csv,math
from archive import root,parse,unit
ink='0.07 0.16 0.26'
pale='0.83 0.87 0.89'
colors=['0.03 0.46 0.47','0.78 0.26 0.13','0.23 0.34 0.68','0.52 0.27 0.56']
class Plot:
    def __init__(self,w,h):
        self.w,self.h=w,h
        self.out=['1 J 1 j']
    def label(self,x,y,txt,size=10,color=ink):
        self.out.append(f'{color} rg BT /F {size} Tf {x:.2f} {y:.2f} Td ({txt}) Tj ET')
    def line(self,pts,col=pale,width=.65):
        self.out.append(f'{col} RG {width} w '+' '.join(f'{x:.2f} {y:.2f} '+('l' if i else 'm') for i,(x,y) in enumerate(pts))+' S')
    def pdf(self):
        stream='\n'.join(self.out)+'\n'
        obj=['<< /Type /Catalog /Pages 2 0 R >>','<< /Type /Pages /Kids [3 0 R] /Count 1 >>',
             f'<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {self.w} {self.h}] /Resources << /Font << /F 4 0 R >> >> /Contents 5 0 R >>',
             '<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>',
             f'<< /Length {len(stream)} >>\nstream\n{stream}endstream']
        data='%PDF-1.4\n'
        ix=['0000000000 65535 f ']
        for i,v in enumerate(obj,1):
            ix.append(f'{len(data):010d} 00000 n ')
            data+=f'{i} 0 obj\n{v}\nendobj\n'
        n=len(data)
        return (data+'xref\n0 6\n'+'\n'.join(ix)+f'\ntrailer\n<< /Size 6 /Root 1 0 R >>\nstartxref\n{n}\n%%EOF\n').encode()
def histories():
    p=Plot(520,203)
    tags=['TD0-1','TD0-2','TD2-2','TD3-4']
    for i,tag in enumerate(tags):
        x=68+114*i
        p.line([(x,190),(x+18,190)],colors[i],2.6)
        p.label(x+23,186,tag,11)
    for x0,w,limit,title in [(32,193,.01,'First 10 ms'),(274,234,10,'Full 10 s')]:
        for j in range(5):
            y=34+31*j
            p.line([(x0,y),(x0+w,y)])
            p.label(x0-26,y-3,f'{j/4:.2f}',9)
        for t in ([0,2,4,6,8,10] if limit<1 else [0,1,2,4,6,8,10]):
            x=x0+w*t/10
            p.label(x-3,19,str(t),9)
            p.line([(x,34),(x,158)])
        p.label(x0+w/2-24,3,title,10)
        for j,tag in enumerate(tags):
            points=[]
            for row in parse(root/'archive'/tag/'envelope.csv'):
                a,b=row[:2]
                if a>limit*unit:break
                for m in range(5):
                    s=m/5
                    x=(a+(b-a)*s)/unit
                    if x>limit:x=limit;s=(x*unit-a)/(b-a)
                    y=sum(math.comb(5,i)*s**i*(1-s)**(5-i)*(row[5+2*i]+row[6+2*i]) for i in range(6))/(2*unit)
                    points.append((x0+w*x/limit,34+124*y))
                    if x>=limit:break
            p.line(points,colors[j],1.45)
    return p.pdf()
def ladder():
    p=Plot(520,154)
    vals=list(csv.DictReader((root/'study/refinement.csv').open()))
    for j,(tag,lo,hi) in enumerate([('TD0-2',.484,.496),('TD3-4',.0925,.0940)]):
        x0=48+j*257
        row=next(r for r in vals if r['case']==tag and r['time_s']=='1.0')
        p.label(x0,139,tag+'   /   fractional power at 1 s',11)
        for i in range(4):
            y=22+i*33
            p.label(x0-42,y-3,f'{lo+(hi-lo)*i/3:.4f}',10)
            p.line([(x0,y),(x0+191,y)])
        pts=[]
        for i in range(4):
            x=x0+9+57*i
            y=22+99*(float(row[f'M{i+1}'])-lo)/(hi-lo)
            p.label(x-7,5,f'M{i+1}')
            pts.append((x,y))
            p.line([(x-1,y),(x+1,y)],colors[j],5)
        p.line(pts,colors[j],1.55)
    return p.pdf()
if __name__=='__main__':
    for name,fn in [('histories',histories),('ladder',ladder)]:
        (root/'paper'/(name+'.pdf')).write_bytes(fn())
