#ifndef UTIL
#define UTIL

inline long double ratio(const ZZ &x, const ZZ &y)
// returns an approximation of x/y, signs ignored
{
  long double r=((long double)to_double(x))/to_double(y);
  return r>0?r:-r;
}

inline void longlong2ZZ(ZZ & x, long long y)
{
  long long y2=y>0?y:-y;
  ZZFromBytes(x,(unsigned char *)&y2,8);
  if(y<0) negate(x,x);
}

inline long long ZZ2longlong(const ZZ & x)
{
  ZZ temp;
  trunc(temp,x,63);
  long long t;
  unsigned char *p=(unsigned char *)&t;
  BytesFromZZ(p,temp,8);
  return t;
}

inline unsigned long extractbits(const ZZ &x, int low, int high)
// returns the bits in positions low to high (inclusive) in a longlong value.
// assumes high<=low+60 for 32-bit longs/64-bit longlongs
{
  static ZZ temp1, temp2;
  RightShift(temp1,x,low);
  trunc(temp2,temp1,high-low+1);
  return to_ulong(temp2);
}
inline unsigned long long extractbitsL(const ZZ &x, int low, int high)
// returns the bits in positions low to high (inclusive) in a longlong value.
// assumes high<=low+60 for 32-bit longs/64-bit longlongs
{
  static ZZ temp1, temp2;
  RightShift(temp1,x,low);
  trunc(temp2,temp1,high-low+1);
  return ZZ2longlong(temp2);
}

void binaryprint(unsigned long x)
{
  for(int i=31; i>=0; i--)
    cout << ( (x & (1ul<<i)) >> i );
  cout << endl;
}

long Jacobi(long a,long n)
{
  long t=1,nmod8;
  long tmp;
  if(a<0) { a=-a; if(n%4==3) t=-t; }
  while(a!=0)
  {
    nmod8=(n%8);
    while(a%2==0)
      { a>>=1; if(nmod8==3 || nmod8==5) t=-t; }
    tmp=a; a=n; n=tmp; // swap(a,n);
    if(a%4==3 && n%4==3) t=-t;
    a = a%n;
  }
  if(n==1) return t; else return 0;
}

inline long Jacobi(const ZZ& a,long n)
  { return Jacobi( a%n, n ); }

inline long Jacobi(long a, const ZZ& n)
{
  long t=1,nmod8;
  //nmod8=(digit(n,0)&7); //n%8;
  nmod8=trunc_long(n,8);
  if(a<0) { a=-a; if(nmod8%4==3) t=-t; }
  while(a%2==0)
    { a>>=1; if(nmod8==3 || nmod8==5) t=-t; }
  if(a%4==3 && nmod8%4==3) t=-t;
  t=t*Jacobi(n,a);
  return t;
}
long Jacobi(long a, const ZZ& n, long nmoda)
{
  long t=1,nmod8;
  int even=0;
  //nmod8=(digit(n,0)&7); //n%8;
  nmod8=trunc_long(n,8);
  if(a<0) { a=-a; if(nmod8%4==3) t=-t; }
  while(a%2==0)
    { a>>=1; even=1; if(nmod8==3 || nmod8==5) t=-t; }
  if(a%4==3 && nmod8%4==3) t=-t;
  if(even)
    t=t*Jacobi(nmoda%a,a);
  else
    t=t*Jacobi(nmoda,a);
  return t;
}


#endif
