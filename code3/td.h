// Trial division routines used with k-ary GCD algorithm
//
//

long primes[]={2,3,5,7,11,13,17,19,23,29};
int numprimes=10;
long wheel[]={1,7,11,13,17,19,23,29};
int numwheel=8;

void TD1(ZZ & u, ZZ & v, long limit, ZZ & g)
// removes common factors of u,v up to limit, and saves them in g
// uses a wheel of size 30 to loop through possible divisors
{
  long d;
  int i;
  g=1;
  int twosinu=MakeOdd(u);
  int twosinv=MakeOdd(v);
  for(i=1,d=primes[i]; i<numprimes && d<=limit; i++,d=primes[i])
  {
    long umodd=u%d;
    long vmodd=v%d;
    while(umodd==0 && vmodd==0)
      { u/=d; v/=d; g*=d; umodd=u%d; vmodd=v%d; }
  }
  for(i=0; i<numwheel; i++)
    for(d=wheel[i]+30; d<=limit; d+=30)
    {
      long umodd=u%d;
      long vmodd=v%d;
      while(umodd==0 && vmodd==0)
        { u/=d; v/=d; g*=d; umodd=u%d; vmodd=v%d; }
    }
  g <<= min(twosinu,twosinv);
}

void TD2(ZZ & x, long limit)
// removes all factors of x below limit
{
  long d;
  int i;
  MakeOdd(x);
  for(i=1,d=primes[i]; i<numprimes && d<=limit; i++,d=primes[i])
  {
    long xmodd=x%d;
    while(xmodd==0) { x/=d; xmodd=x%d; }
  }
  for(i=0; i<numwheel; i++)
    for(d=wheel[i]+30; d<=limit; d+=30)
    {
      long xmodd=x%d;
      while(xmodd==0) { x/=d; xmodd=x%d; }
    }
}
