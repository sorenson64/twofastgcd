#include "util.h"

int LJAC_BITS=30;

// assumes U>=V; len(U)-len(V)<=LJAC_BITS/2
// code is straight from ISSAC'95 paper, section 2.3
void lehmer(const ZZ &U, const ZZ& V, long &xu, long &yu, long &xv, long &yv,
  int debug=0)
{
if(debug) cout << "In Lehmer procedure\n";
  int ulen=NumBits(U);
  int h=ulen-LJAC_BITS;
  long uhat = extractbits(U,h,ulen);
  long vhat = extractbits(V,h,NumBits(V));
  long xprev=1, yprev=0, x=0, y=1, q, r;
  long xprevprev, yprevprev;
  int i=0;
  int done=0;
  do {
if(debug) cout<<uhat<<" "<<vhat<<" "<<xprev<<" "<<yprev<<" "<<x<<" "<<y<<endl;
    xprevprev=xprev;
    yprevprev=yprev;
    q=uhat/vhat;
    r=xprev-q*x; xprev=x; x=r;
    r=yprev-q*y; yprev=y; y=r;
    r=uhat-q*vhat; uhat=vhat; vhat=r;
    i++;
if(debug) cout << "i=" << i << endl;
    if(i%2==0) // i is even
      done = (vhat < -x) || (uhat-vhat < y-yprev);
    else
      done = (vhat < -y) || (uhat-vhat < x-xprev);
  } while(!done);
if(debug) cout<<uhat<<" "<<vhat<<" "<<xprev<<" "<<yprev<<" "<<x<<" "<<y<<endl;
  xu=xprevprev; yu=yprevprev; xv=xprev; yv=yprev;
}

// this version uses double-digits
void lehmer2(const ZZ &U, const ZZ& V, long &xu, long &yu, long &xv, long &yv,
  int debug=0)
{
if(debug) cout << "In Lehmer procedure\n";
  int ulen=NumBits(U);
  int h=ulen-LJAC_BITS;
  long long uhat = extractbits(U,h,ulen);
  long long vhat = extractbits(V,h,NumBits(V));
  long long xprev=1, yprev=0, x=0, y=1, q, r;
  long long xprevprev, yprevprev;
  int i=0;
  int done=0;
  do {
if(debug) cout<<uhat<<" "<<vhat<<" "<<xprev<<" "<<yprev<<" "<<x<<" "<<y<<endl;
    xprevprev=xprev;
    yprevprev=yprev;
    q=uhat/vhat;
    r=xprev-q*x; xprev=x; x=r;
    r=yprev-q*y; yprev=y; y=r;
    r=uhat-q*vhat; uhat=vhat; vhat=r;
    i++;
if(debug) cout << "i=" << i << endl;
    if(i%2==0) // i is even
      done = (vhat < -x) || (uhat-vhat < y-yprev);
    else
      done = (vhat < -y) || (uhat-vhat < x-xprev);
    done = done || abs(x)>NTL_RADIX || abs(y)>NTL_RADIX;
  } while(!done);
if(debug) cout<<uhat<<" "<<vhat<<" "<<xprev<<" "<<yprev<<" "<<x<<" "<<y<<endl;
  xu=xprevprev; yu=yprevprev; xv=xprev; yv=yprev;
}

//==========================================================================
// computes the factor f such that (U/V) = f*(aU+bV/odd(cU+dV))
//  and returns the values of aU+bV and the odd part of cU+dV
//  assumes V is odd
long jtrans(const ZZ&U, ZZ&V, long a, long b, long c, long d,
  ZZ & aUbV, ZZ& cUdV_odd, int debug=0)
{
if(debug) cout << "In jtrans procedure\n";
  long t=1;
  long oldc=abs(c);

  if(c==0)
  {
    mul(aUbV,V,b);
    add(aUbV,U,aUbV);
    cUdV_odd=V;
    return 1;
  }
  static ZZ q;
  static ZZ Vtimess;
  //long Vmodc = V%abs(c);
  long Vmodc = DivRem(q,V,abs(c));
  long VmodcOld = Vmodc;
  long s=gcd(abs(c),Vmodc);
if(debug)
{
cout << "\tU=" << U << endl;
cout << "\tV=" << V << endl;
cout << "\ta=" << a << " b="<<b<<" c="<<c<<" d="<<d<<endl;
cout << "\ts=" << s << endl;
cout << "\t" << a*U+b*V << endl;
cout << "\t" << c*U+d*V << endl;
cout << "\tad-bc="<<a*d-b*c<<endl;
}
  if(s!=1)
  {
    t *= Jacobi(U,s);
    if(t==0) return 0;
    c/=s; Vmodc/=s;
    //V/=s; 
    DivRem(Vtimess,V,s); swap(V,Vtimess);
  }
  t *= Jacobi(c,V,Vmodc);
  static ZZ w;
  //w = c*U+d*V;
  mul(w,c,U);
  mul(q,d,V); // using q as a temporary here
  add(w,w,q);
if(debug) cout << "\tw=" << w << endl;
  long Vmod8 = digit(V,0)&7;
// make sure w is positive
  if(w<0) { negate(w,w); if(Vmod8%4==3) t=-t; }
// make sure w is odd
  int e=MakeOdd(w);
  if(e%2==1)
    if(Vmod8==3 || Vmod8==5) t= -t;
// flip!
  long Vmod4=Vmod8&3;
  long wmod4=digit(w,0)&3;
  if(Vmod4==3 && wmod4==3) t= -t;
// worry about whether gcd(s,w)==1
  long wmods,g,Vmods=-1,wmodoldc=-1;
  if(s!=1) // fix the case when gcd(w,s)!=1
  {
    //wmods = w%s;
    wmodoldc = w%oldc;
    wmods = wmodoldc%s;
    g=gcd(wmods,s);
    while(g!=1)
    {
if(debug) cout << "\t\tg=" << g << endl;
      if(Vmods<0) Vmods=V%s;
      w/=g; t*= Jacobi(Vmods%g,g);
if(debug) cout << "\t\tw =" << w << endl;
      //wmods = w%s;
      wmodoldc = w%oldc;
      wmods = wmodoldc%s;
      g=gcd(wmods,s);
    }
    if(debug) cout << "\tw=" << w << endl;
  }
// multiply through by the "old" value of c
  wmod4=digit(w,0)&3;
  if(wmodoldc>0)
    t *= Jacobi(c,w,wmodoldc%abs(c));
  else
    t *= Jacobi(c,w);
  if(a*d-b*c*s == 1)
    { if(wmod4==3) t= -t; }
  else if(a*d-b*c*s != -1) { cerr << "Error: |ad-bc| != 1!\n"; return 0; }
  //aUbV=a*U+(b*s)*V;
  mul(aUbV,a,U);
if(debug) cout << "\t\tb="<<b<<" s="<<s<<" b*s="<<b*s<<endl;
  if(s==1)
    mul(q,b,V); // again, using q as a temporary
  else
    mul(q,b,Vtimess); // again, using q as a temporary
  add(aUbV,q,aUbV);
  if(aUbV<0)
    { negate(aUbV,aUbV); if(wmod4==3) t= -t; }
  swap(cUdV_odd,w);
  return t;
}


//==========================================================================
long jacobi_lehmer(const ZZ &x, const ZZ& y, int &iters)
{
  long ta,tb,tc,debug=0,check=0;
  long t=1,num2s,nmod8,nmod4,amod4,t1;
  long xa,ya,xn,yn;
  static ZZ a,anew;
  static ZZ n,nnew;
  a=x; n=y;
  while(!IsZero(a))
  {
if(debug) cout << "a=" << a << endl;
if(debug) cout << "n=" << n << endl;
    if (a<n && NumBits(n)-NumBits(a)<=LJAC_BITS/2 && NumBits(a)>LJAC_BITS)
    {
if(debug) cout << "Entering Lehmer...\n";
      lehmer2(n,a,xn,yn,xa,ya,debug); // computes lehmer coefficients
//      if(iters==32 || iters==31) debug=1; else debug=0;
if(debug) cout << Jacobi(a,n) << "= ";
if(check) ta=Jacobi(a,n);
      t1=jtrans(a,n,ya,xa,yn,xn,anew,nnew,debug);
      t*=t1;
      if(t==0) return 0;
      tb=t1;
if(check) tc=Jacobi(anew,nnew);
if(debug) cout << t1 << "*" << Jacobi(anew,nnew) << endl;
if(debug) cout << "\ta-new= " << anew << endl;
if(debug) cout << "\tn-new= " << nnew << endl;
if(check) if(ta!=tb*tc) { cout<<iters<<endl; exit(0); }
      swap(a,anew); swap(n,nnew);
    }
if(debug) cout << "Euclidean step\n";
    num2s = MakeOdd(a);
    nmod8 = digit(n,0) &7;
    nmod4 = nmod8 &3;
    amod4 = digit(a,0) &3;
    if(num2s%2==1)
      if(nmod8==3 || nmod8==5) t= -t;
    swap(a,n);
    if(amod4==3 && nmod4==3) t= -t;
    //rem(a,a,n);
    QuickRem(a,n);
if(0 || debug) cout << iters << endl;
    iters++;
  }
  if(IsOne(n)) return t;
  return 0;
}

