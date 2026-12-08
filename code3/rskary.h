#include "kary.h"

long jacobi_rskary(const ZZ &x, const ZZ& y, int &iters)
{
  long t=1,num2s,vmod8,vmod4,umod4;
  long a,b,d;
  static ZZ u;
  static ZZ v;
  static ZZ tmp;
  long vmoda;
  u=x; v=y;
  while(!IsZero(u))
  {
    vmod8 = digit(v,0) &7;
    vmod4 = vmod8 &3;
    if(sign(u)<0)
      { negate(u,u); if(vmod4==3) {t=-t;}}
    num2s = MakeOdd(u);
    umod4 = digit(u,0) &3;
    if(num2s%2==1)
      if(vmod8==3 || vmod8==5) {t= -t;} 
    if(u<v)
    {
      swap(u,v);
      if(umod4==3 && vmod4==3) { t= -t;} 
    }
    findab(u,v,a,b);
    vmoda=v%a;
    d=gcd(a,vmoda);
    if(d==1)
      t = t*Jacobi(a,v,vmoda);
    else
    {
      a/=d; v/=d; vmoda/=d;
      t = t*Jacobi(a,v,vmoda)*Jacobi(u%d,d);
    }
    if(t==0) return 0;
    //u=(a*u+b*v)/k;
    u*=a;
    //_ntl_zsmul(v.rep,b,&tmp.rep);
    mul(tmp,b,v); //tmp=b*v;
    u+=tmp;
//    u>>=kbits;
    iters++;
  }
  if(IsOne(v)) return t;
  return 0;
}

