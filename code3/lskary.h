#include "util.h"

int r=30;

void Lfind(const ZZ&U, const ZZ&V, int r, long &a, long &b, int debug=0)
{
  int Ulen=NumBits(U);
  int start=Ulen-2*r;
  if(start<0) start=0;
  if(r<=15)
  {
    long k=1; k<<=r;
    long u = extractbits(U,start,Ulen);
    long v = extractbits(V,start,Ulen);
    long x1=u,x2=1,x3=0,y1=v,y2=0,y3=1,z1,z2,z3;
    long q;
if(debug) cout << "\tuhat=" << u << " vhat=" << v << endl;
    while(y1>u/(k+1))
    {
      q=x1/y1;
      z1=x1-q*y1; z2=x2-q*y2; z3=x3-q*y3;
      x1=y1; x2=y2; x3=y3;
      y1=z1; y2=z2; y3=z3;
    }
    a=y2; b=y3;
  }
  else // r>15
  {
    long long k=1; k<<=r;
    long long u = extractbitsL(U,start,Ulen);
    long long v = extractbitsL(V,start,Ulen);
    long long x1=u,x2=1,x3=0,y1=v,y2=0,y3=1,z1,z2,z3;
    long long q;
if(debug) cout << "\tuhat=" << u << " vhat=" << v << endl;
    while(y1>u/(k+1))
    {
      q=x1/y1;
      z1=x1-q*y1; z2=x2-q*y2; z3=x3-q*y3;
      x1=y1; x2=y2; x3=y3;
      y1=z1; y2=z2; y3=z3;
    }
    a=y2; b=y3;
  }
if(debug) cout << "\ta=" << a << " b=" << b << endl;
}

void gcd_lskary(const ZZ &x, const ZZ& y, int &iters, int &sbits, ZZ& g)
{
  long a,b,d;
  static ZZ U,V,T;
  U=x; V=y;
  long k=(1ul << r);
  long t1,t2;
  g=1;
  while(!IsZero(U))
  {
    if(sign(U)<0) negate(U,U);

    if(U<V) { swap(U,V); }

    long e = (NumBits(U)-NumBits(V))/r; // amount to shift
    if(e>0)
      T = V << (r*e);
    else
      T = V;
    if(T>U) T>>=r; // this shouldn't happen normally

    Lfind(U,T,r,a,b,0); // compute the (a,b) coefficients

    long Vmoda = V%abs(a);
    long d=gcd(Vmoda,abs(a));
    if(d>1)
    {
      a/=d; V/=d; T/=d;
      long ud=gcd(U%d,d);
      if(ud>1) { U/=ud; g*=ud; }
    }
    T*=b;
    U*=a;
    add(U,T,U);

    iters++;
  }
  g*=V;
}

void gcd_lskary_div(const ZZ &x, const ZZ& y, int &iters, int &sbits, ZZ& g)
{
  long a,b,d;
  static ZZ U,V,T,usave,vsave;
  U=x; V=y;
  usave=U; vsave=V;
  long k=(1ul << r);
  long t1,t2;
  //g=1;
  while(!IsZero(U))
  {
    if(sign(U)<0) negate(U,U);

    if(U<V) { swap(U,V); }

    long e = (NumBits(U)-NumBits(V))/r; // amount to shift
    if(e>0)
      T = V << (r*e);
    else
      T = V;
    if(T>U) T>>=r; // this shouldn't happen normally

    Lfind(U,T,r,a,b,0); // compute the (a,b) coefficients

    T*=b;
    U*=a;
    add(U,T,U);

    iters++;
  }
  //g*=V;
  sbits+=NumBits(V);
  GCD(g,usave,V);
  GCD(g,vsave,g);
  sbits-=NumBits(g);
}
