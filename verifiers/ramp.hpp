// Positive interval operations under FE_UPWARD. Only the residual is signed.
#include "nodes.hpp"
struct I { double l,u; };
inline double down(double a,double b){return -(-a*b);}
inline I mul(I a,I b){return {down(a.l,b.l),a.u*b.u};}
inline I divi(I a,I b){return {-(-a.l/b.u),a.u/b.l};}
inline I comp(I a){return {-(a.u-1),1-a.l};}
inline I point(double x){return {x,x};}
inline I addi(I a,I b){return {-(-a.l-b.l),a.u+b.u};}
inline double pick(I a,int sign){return sign>0?a.u:a.l;}
// E(x) = 1 - x(1 - x/2(...)). Alternating-series tail in [0,1].
// A(x) = integral_0^1 E(tx) dt.
I horner(I x,int first,int last){
  I r={0,1};
  for(int j=last;j>=first;--j)r=comp(mul(divi(x,point(j)),r));
  return r;
}
I tableE[1025];
struct Change { Seg *z; double length,weight; };
vector<Change> changes;
void rampSetup(){
  for(int k=0;k<=1024;k++){
    I r=horner(point(k/4096.),1,16);
    for(int j=0;j<7;j++)r=mul(r,r);
    tableE[k]=r;
  }
  V mass(N);
  for(size_t j=0;j<ray.size();j++){
    auto &t=M.tracks[j/2];
    need(ray[j].size()<=1024,"ray length");
    for(size_t i=0;i<ray[j].size();i++){
      Seg &z=ray[j][i]; auto &s=t.segs[i];
      int p=j%2;
      need(!fesetround(FE_TONEAREST),"nearest");
      double w=t.weight*M.pol_w[p]*s.len/M.fsr_vol_exact[s.fsr];
      double d=s.len/M.pol_sin[p];
      need(!fesetround(FE_UPWARD),"upward");
      need(w>0 && d>0 && isfinite(d),"segment");
      if(st[0][z.k]!=st[1][z.k])changes.push_back({&z,d,w});
      for(int g=0;g<7;g++){
        need(z.e[g]>=0 && z.e[g]<=1 && z.om[g]<=1,"attenuation");
        mass[z.k+g]+=2*(w+z.a[g]+z.b[g]);
      }
    }
  }
  for(int i=0;i<N;i++){
    double x=st[0][i],y=st[1][i],dx=max(x-y,y-x);
    need(mass[i]<6 && 3*dx+0.02<min(x,y) && max(x,y)+3*dx<6 &&
         vel[i]<3e9 && ns[i]<2 && pr[i]<2,"analytic domain");
    for(int g=0;g<7;g++)need(max(sc[0][7*i+g],sc[1][7*i+g])<3,"scattering");
    for(int h=0;h<8;h++)need(de[8*i+h]<1,"delayed");
  }
  need(qh<1,"root domain");
}
void update(I *total,int sign){
  dispatch_apply(nt, DISPATCH_APPLY_AUTO, ^(size_t l){
    int old=fegetround();
    if(fesetround(FE_UPWARD))abort();
    for(size_t j=l;j<changes.size();j+=nt){
      auto c=changes[j]; Seg &z=*c.z;
      for(int g=0;g<7;g++){
        I x=mul(total[z.k+g],point(c.length)), e,o,a,b;
        if(x.u<0.25){
          b=mul(divi(x,point(2)),horner(x,3,14));
          a=comp(b); o=mul(x,a); e=comp(o);
        }else{
          if(!(x.u<32))abort();
          int k=int(x.l*32);
          I r={-(k/32.-x.l),x.u-k/32.};
          e=mul(tableE[k],horner(r,1,10)); o=comp(e);
          a=divi(o,x); b=comp(a);
        }
        if(!(e.l>=0 && o.l>=0 && a.l>=0 && b.l>=0))abort();
        z.e[g]=pick(e,sign); z.om[g]=pick(o,sign);
        z.a[g]=pick(mul(point(c.weight),a),sign);
        z.b[g]=pick(mul(point(c.weight),b),sign);
      }
    }
    if(fesetround(old))abort();
  });
}
double rampResidual(const V& y,int64_t a,int64_t b,double hl,double hh){
  V mn(n,1);
  for(int i=0;i<6*n;i++){
    need(y[i]>1e-10 && y[i]<1,"analytic scale");
    mn[i%n]=min(mn[i%n],y[i]);
  }
  need(hh<.04,"ramp length");
  // Cauchy derivative estimate on |time-real|=3.  See paper.
  double rem=0,err=0;
  int level=0;
  for(;;level++){
    rem=1e30*hh;
    for(int i=0;i<5;i++)rem*=7/hl;
    for(size_t j=0;j<nodes[level].size();j++)rem*=hh/12;
    if(rem<1e-9 || level==5)break;
  }
  vector<I> total(N);
  V top(n),bot(n),der(n),src(N),out(n);
  for(int t:nodes[level]){
    const int64_t sec=1000000000000LL;
    int64_t u=256*a+t*(b-a);
    if(a>=sec)u=512*sec-u;
    I f=divi(point(double(u)),point(256e12));
    auto interp=[&](double l,double r){return l==r?point(l):addi(mul(comp(f),point(l)),mul(f,point(r)));};
    for(int i=0;i<N;i++)total[i]=interp(st[0][i],st[1][i]);
    double s=t/256., r=1-s;
    double B[]={r*r*r*r*r,5*s*r*r*r*r,10*s*s*r*r*r,10*s*s*s*r*r,5*s*s*s*s*r,s*s*s*s*s};
    double D[]={5*r*r*r*r,20*s*r*r*r,30*s*s*r*r,20*s*s*s*r,5*s*s*s*s};
    for(int sign:{1,-1}){
      V &z=sign==1?top:bot;
      fill(z.begin(),z.end(),0.);
      fill(der.begin(),der.end(),0.);
      for(int d=0;d<6;d++)for(int i=0;i<n;i++){
        z[i]+=sign*B[d]*y[d*n+i];
        if(d<5)der[i]+=D[d]*(sign*y[d*n+i]-sign*y[(d+1)*n+i]);
      }
      for(auto &v:z)v*=sign;
    }
    for(int sign:{1,-1}){
      V &z=sign==1?top:bot, &other=sign==1?bot:top;
      if(sign==1){
        fill(der.begin(),der.end(),0.);
        for(int d=0;d<5;d++)for(int i=0;i<n;i++)der[i]+=D[d]*(y[d*n+i]-y[(d+1)*n+i]);
      }else{
        fill(der.begin(),der.end(),0.);
        for(int d=0;d<5;d++)for(int i=0;i<n;i++)der[i]+=D[d]*(y[(d+1)*n+i]-y[d*n+i]);
      }
      for(int k=0;k<N;k+=7){
        int j=yp[k/7]; double p=production(k,z.data(),sign,sign==1?qh:ql);
        for(int i=k;i<k+7;i++){
          double v=pr[i]*p;
          for(int h=0;h<7;h++){
            int l=7*i+h;
            v+=pick(interp(sc[0][l],sc[1][l]),sign)*(sign*z[k+h]);
          }
          if(j>=0)for(int h=0;h<8;h++)v+=de[8*i+h]*(sign*z[j+h]);
          src[i]=v/pick(total[i],-sign);
        }
        if(j>=0)for(int h=0;h<8;h++)out[j+h]=lam[h]*(p-sign*other[j+h]);
      }
      update(total.data(),sign);
      sweep(src,out);
      for(int i=0;i<n;i++){
        double v=out[i];
        if(i<N){
          v-=sign*other[i];
          v*=pick(total[i],v>=0?1:-1);
          v*=vel[i];
        }
        double e=(v*(v>=0?hh:hl)+der[i])/mn[i];
        need(isfinite(e),"ramp residual");
        err=max(err,e);
      }
    }
  }
  return 4*err+rem;
}
