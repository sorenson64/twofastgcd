#ifndef KARY
#define KARY

#include "util.h"
#include "gcd.h"
#include "td.h"
#include <NTL/xdouble.h>

int kbits;
long sqrtk;
long k1;
long long k;
ZZ kz,sqrtkz;
long mask1;
long long mask2;

typedef long integer;

void setk(int bitsin) // assumes kbits <= 60, even
{
  kbits=bitsin;
  k=1; k<<=kbits;
  kz=1; kz<<=kbits;
  sqrtkz=1; sqrtkz<<=(kbits/2);
  if(kbits<=30) { k1=k; mask1=k1-1; }
  else { mask2=k-1; }
  if(kbits%2==0)
    sqrtk=(1l << (kbits/2));
  else
    sqrtk=long(sqrt(double(k)))+1;
}

inline long modk(const ZZ& x) // assumes x>0
{
  //return digit(x,0)&mask1;
  return trunc_long(x,kbits);
}

inline long long modkL(const ZZ& x) // assumes x>0
{
  // first, x mod 2^60:
  static ZZ last60;
  trunc(last60,x,60);
  long long xmodk = ZZ2longlong(last60);
  return xmodk&mask2;
}

long uvinv(const ZZ& u, const ZZ& v)
{
  long umodk=modk(u),vmodk=modk(v), vinv, d,t;
  d=exgcd(vmodk,k,vinv,t);
  if(vinv<0) vinv=k1+vinv;
  long long tmp=vinv;
  tmp *= umodk;
  return tmp&mask1;
}

long long uvinvL(const ZZ& u, const ZZ& v)
{
  static ZZ umodk;
  trunc(umodk,u,kbits);
  long long vmodk=modkL(v), vinv, d,t;
  d=exgcd(vmodk,k,vinv,t);
  if(vinv<0) vinv=k+vinv;
  static ZZ tmp;
  longlong2ZZ(tmp,vinv);
  tmp *= umodk;
  return modkL(tmp);
}

long long myround(double x)
{
  if(x>0) return (long long)(x+0.5);
  else return -((long long)(-x+0.5));
}

static void reduce2(integer a, integer &x, integer b, integer &y)
// Uses Bradley's coefficient reduction method.
{
  if(a>b) { reduce2(b,y,a,x); return; }
  integer g=gcd(a,b);
  integer bb = (b/g), aa=(a/g);
  integer c=myround(double(x)/ bb);
  x=x-c*bb;
  y=y+c*aa;
}

static void reduce(integer a, integer &x, integer b, integer &y)
{
  int apos = (a>0)?1:-1;
  int bpos = (b>0)?1:-1;
  x *= apos; y *= bpos;
  reduce2( a*apos, x, b*bpos, y);
  x *= apos; y *= bpos;
}

void findab(const ZZ& uin, const ZZ& vin, long& a, long& b)
{
//cout << "\t\t" << uin << " " << vin << endl;
  if(kbits<=30) // then use longs for computations
  {
    static long ux,uy,vx,vy,u,v,r,rx,ry,q,vuinv;
    vuinv=uvinv(vin,uin);
    {
      ux=1;uy=0;vx=0;vy=1;u=vuinv;v=k1;
      while(v>0)
      {
        q=u/v; r=u-q*v;
        rx=ux-q*vx; ux=vx; vx=rx;  ry=uy-q*vy; uy=vy; vy=ry; 
        u=v; v=r;
        if(v<=sqrtk) { b=-vx; a=v; return; }
      }
    }
    a=1; b=k1-vuinv;
  }
  else // must use longlong (64-bit)
  {
    static long long vuinv,ux,uy,vx,vy,u,v,r,rx,ry,q;
    vuinv=uvinvL(vin,uin);
    {
      ux=1;uy=0;vx=0;vy=1;u=vuinv;v=k;
      while(v>0)
      {
        q=u/v; r=u-q*v;
        rx=ux-q*vx; ux=vx; vx=rx;  ry=uy-q*vy; uy=vy; vy=ry; 
        u=v; v=r;
        if(v<=sqrtk) { b=-vx; a=v; return; }
      }
    }
    a=1; b=k-vuinv;
  }
}

inline double abdist(double ratio, long a, long b)
{
  return fabs(b*ratio +a); 
}

void findab2(const ZZ& uin, const ZZ& vin, long& a, long& b)
{
  if(kbits<=30) // then use longs for computations
  {
    static long ux,uy,vx,vy,u,v,r,rx,ry,q,vuinv;
    vuinv=uvinv(vin,uin);
    double ratio=to_double(to_xdouble(vin)/to_xdouble(uin)); // approximate u/v
//cout << "\t\t" << uin << " " << vin << " " << ratio << endl;
    long savea=1, saveb=-vuinv;
    double distance=abdist(ratio,savea,saveb),dsave;
    {
      ux=1;uy=0;vx=0;vy=1;u=vuinv;v=k1;
//cout << "\t\t\t" << savea <<" "<< saveb <<" "<<double(-savea)/saveb << endl;
      while(v>0)
      {
        q=u/v; r=u-q*v;
        rx=ux-q*vx; ux=vx; vx=rx;  ry=uy-q*vy; uy=vy; vy=ry; 
        u=v; v=r;
//cout << "\t\t" << v <<"\t"<< vx <<"\t"<<double(-v)/vx<<"\t"<<ratio<< endl;
	if(v!=0 && vx!=0)
	{
          dsave=abdist(ratio,v,vx);
	  if(distance >= dsave) 
	  {
	    savea=v; saveb=-vx; distance=dsave;
//cout << "\t\t\tnew:" << savea <<" "<< saveb <<" "<<double(-savea)/saveb << endl;
	  }
	  //else break;
	}
        //if(v<=sqrtk) { b=-vx; a=v; return; }
      }
    }
    a=savea; b=saveb; return;
  }
  else // must use longlong (64-bit), so use old method (b/c a,b long)
  {
    static long long vuinv,ux,uy,vx,vy,u,v,r,rx,ry,q;
    vuinv=uvinvL(vin,uin);
    {
      ux=1;uy=0;vx=0;vy=1;u=vuinv;v=k;
      while(v>0)
      {
        q=u/v; r=u-q*v;
        rx=ux-q*vx; ux=vx; vx=rx;  ry=uy-q*vy; uy=vy; vy=ry; 
        u=v; v=r;
        if(v<=sqrtk) { b=-vx; a=v; return; }
      }
    }
    a=1; b=k-vuinv;
  }

}

void findab3(const ZZ& uin, const ZZ& vin, ZZ& a, ZZ& b)
{
    static ZZ ux,uy,vx,vy,u,v,r,rx,ry,q,vuinv,uinv;
    trunc(u,uin,kbits);
    trunc(v,vin,kbits);
    InvMod(uinv,u,kz);
    MulMod(vuinv,v,uinv,kz);
    {
      ux=1;uy=0;vx=0;vy=1;u=vuinv;v=kz;
      while(v>0)
      {
        //q=u/v; r=u-q*v;
	DivRem(q,r,u,v);
        //rx=ux-q*vx; ux=vx; vx=rx;  ry=uy-q*vy; uy=vy; vy=ry; 
	ux-=q*vx; swap(ux,vx);
	uy-=q*vy; swap(uy,vy);
        //u=v; v=r;
	swap(u,v); swap(v,r);
        if(v<=sqrtkz) { b=-vx; a=v; return; }
      }
    }
    a=1; b=kz-vuinv;
}

void findcd(integer a,integer b, integer &c, integer &d)
{
  integer x,y,g;
  double wt,minwt;
  int emax=kbits;
  g=exgcd(abs(a),abs(b),x,y);
  a/=g; b/=g;
  while(g>1) { emax--; g>>=1; }
  if(a<0) x=-x;
  if(b<0) y=-y;
  minwt=double(abs(x)+abs(y));
  d=-x; c=y;
  for(int i=1; i<=emax; i++)
  {
    x*=2; y*=2;
    reduce(a,x,b,y);
    wt = double(abs(x)+abs(y))/double(1<<i);
    if(wt<minwt) { d=-x; c=y; minwt=wt; }
  }
}

void gcd_kary(const ZZ &x, const ZZ& y, int &iters, int &sbits, ZZ &g)
{
  static ZZ u;
  static ZZ v;
  static ZZ t;
  u=x; v=y;
  int num2su=MakeOdd(u);
  int num2sv=MakeOdd(v);
  int num2s=min(num2su,num2sv);
  long a,b;
  g=1;
  while(!IsZero(u))
  {
    if(sign(u)<0) negate(u,u);
    int x=MakeOdd(u);
    if(u<v) swap(u,v);

    // new code added to perform mods when u,v differ in length
    if(NumBits(u)-NumBits(v)>=kbits/2)
    {
      rem(u,u,v);
      iters++;
      continue;
    }

    findab(u,v,a,b);

    //cout << u%k << " " << v%k << " " <<a<<" " <<b<<endl;
    //cout << (a*(u%k)+b*(v%k))%k << endl;

    long vmoda = v%a;
    long d = gcd(a,vmoda);
    //cout << vmoda << " " << a << " " << d << endl;
    if(d>1)
    {
      v/=d; a/=d; 
      long ud=gcd(u%d,d);
      if(ud>1) { u/=ud; g*=ud; }
    }

    mul(t,b,v);
    u*=a;
    u+=t;
    iters++;
  }
  g*=v;
  g <<= num2s;
}

void gcd_kary_div(const ZZ &x, const ZZ& y, int &iters, int &sbits, ZZ &g)
{
  static ZZ u,usave;
  static ZZ v,vsave;
  static ZZ t;
  u=x; v=y;
  int num2su=MakeOdd(u);
  int num2sv=MakeOdd(v);
  usave=u; vsave=v;
  int num2s=min(num2su,num2sv);
  long a,b;
  g=1;
  while(!IsZero(u))
  {
    if(sign(u)<0) negate(u,u);
    int x=MakeOdd(u);
    if(u<v) swap(u,v);
    // new code added to perform mods when u,v differ in length
    if(NumBits(u)-NumBits(v)>=kbits/2)
    {
      rem(u,u,v);
      iters++;
      continue;
    }
    findab(u,v,a,b);
//   cout << exp(log(u)-log(v)) << " " << double(b)/a << " (1)" <<endl;
    mul(t,b,v);
    u*=a;
    u+=t;
    iters++;
  }
  sbits+=NumBits(v);
  GCD(g,usave,v);
  GCD(g,vsave,g);
  sbits-=NumBits(g);
  g <<= num2s;
}

void gcd_kary_div2(const ZZ &x, const ZZ& y, int &iters, int &sbits, ZZ &g)
{
  static ZZ u,usave;
  static ZZ v,vsave;
  static ZZ t;
  u=x; v=y;
  int num2su=MakeOdd(u);
  int num2sv=MakeOdd(v);
  usave=u; vsave=v;
  int num2s=min(num2su,num2sv);
  long a,b;
  g=1;
  while(!IsZero(u))
  {
    if(sign(u)<0) negate(u,u);
    int x=MakeOdd(u);
    if(u<v) swap(u,v);
    // new code added to perform mods when u,v differ in length
    if(NumBits(u)-NumBits(v)>=kbits/2)
    {
      rem(u,u,v);
      iters++;
      continue;
    }
    findab2(u,v,a,b);
//cout << (to_xdouble(v)/to_xdouble(u)) << " " << double(a)/b << " (2)" <<endl;
//cin.get();
    mul(t,b,v);
    u*=a;
    u+=t;
    iters++;
  }
  sbits+=NumBits(v);
  GCD(g,usave,v);
  GCD(g,vsave,g);
  sbits-=NumBits(g);
  g <<= num2s;
}

void gcd_kary_ZZ(const ZZ &x, const ZZ& y, int &iters, int &sbits, ZZ &g)
{
  static ZZ u,usave;
  static ZZ v,vsave;
  static ZZ t;
  u=x; v=y;
  int num2su=MakeOdd(u);
  int num2sv=MakeOdd(v);
  usave=u; vsave=v;
  int num2s=min(num2su,num2sv);
  ZZ a,b;
  g=1;
  while(!IsZero(u))
  {
    if(sign(u)<0) negate(u,u);
    int x=MakeOdd(u);
    if(u<v) swap(u,v);
    findab3(u,v,a,b);
//   cout << exp(log(u)-log(v)) << " " << double(b)/a << " (1)" <<endl;
    mul(t,b,v);
    u*=a;
    u+=t;
    iters++;
  }
  sbits+=NumBits(v);
  GCD(g,usave,v);
  GCD(g,vsave,g);
  sbits-=NumBits(g);
  g <<= num2s;
}

void gcd_kary_td(const ZZ &x, const ZZ& y, int &iters, int &sbits, ZZ &g)
{
  static ZZ u;
  static ZZ v;
  static ZZ t;
  long a,b;
  u=x; v=y;
  g=1;
  TD1(u,v,sqrtk,g);
  //cout << u <<" "<< v <<" "<< g << endl;
  while(!IsZero(u))
  {
    if(sign(u)<0) negate(u,u);
    int x=MakeOdd(u);
    if(u<v) swap(u,v);
    findab(u,v,a,b);

    //cout << u <<" "<< v <<" "<< g << endl;
    //cout << u%k << " " << v%k << " " <<a<<" " <<b<<endl;
    //cout << (a*(u%k)+b*(v%k))%k << endl;

    mul(t,b,v);
    u*=a;
    u+=t;
    iters++;
  }
  long vbits = NumBits(v);
  TD2(v,sqrtk);
  g*=v;
  sbits+=vbits-NumBits(v);
}

#endif
