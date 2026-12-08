#include "util.h"

long LEHMER_BITS=30;

void msd(const ZZ &x, const ZZ&y, long &xhat, long &yhat)
{
  int maxbits = max( NumBits(x), NumBits(y) );
  xhat = extractbits(x,maxbits-LEHMER_BITS+1,maxbits);
  yhat = extractbits(y,maxbits-LEHMER_BITS+1,maxbits);
}

void gcd_lehmer(const ZZ &x, const ZZ& y, int &iters, int &sbits, ZZ &g)
{
  static ZZ u;
  static ZZ v;
  static ZZ r,r1,r2;
  u=x; v=y;
  long uhat,vhat;
  int finished=0, done;
  long A,B,C,D,q,t;

  do {
    if(u<v) swap(u,v);
    if(v.size()<=1)
      { gcd_euclid(u,v,iters,sbits,g); return; }
    iters++;
    msd(u,v,uhat,vhat);
    A=1; B=0; C=0; D=1;
    done=0;
    while(!done)
    {
      if( vhat+C==0 || vhat+D==0)
        done=1;
      else if( (q=(uhat+A)/(vhat+C)) == (long)((uhat+B)/(vhat+D)) )
      {
        t=A-q*C; A=C; C=t;
        t=B-q*D; B=D; D=t;
        t=uhat-q*vhat; uhat=vhat; vhat=t;
      }
      else done=1;
    }

    if(B==0)
    {
      rem(u,u,v);
      swap(u,v);
    }
    else
    {
      // r=A*u+B*v;
      mul(r1,u,A);
      mul(r2,v,B);
      add(r,r1,r2);
      //v=C*u+D*v;
      u*=C;//mul(r1,C,u);
      v*=D;//mul(r2,D,v);
      add(v,u,v);//add(v,r1,r2);
      swap(u,r);
    }

  } while(!finished);
  swap(g,u);
}


