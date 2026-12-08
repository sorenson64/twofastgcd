
#ifndef GCDH
#define GCDH

#include "util.h"

long gcd(long u,long v)
{
  long r;
  while(v!=0)
    { r=u%v; u=v; v=r; }
  return u;
}
long long gcd(long long u,long long v)
{
  long long r;
  while(v!=0)
    { r=u%v; u=v; v=r; }
  return u;
}

long exgcd(long a, long b, long &x, long &y)
{
  long ux=1,uy=0,vx=0,vy=1,u=a,v=b,r,rx,ry,q;
  int asign=1, bsign=1;
  if(a<0) { a=-a; asign=-1; }
  if(b<0) { b=-b; bsign=-1; }
  while(v>0)
  {
    q=u/v; r=u-q*v;
    rx=ux-q*vx; ux=vx; vx=rx;  ry=uy-q*vy; uy=vy; vy=ry; 
    u=v; v=r;
  }
  x=asign*ux; y=bsign*uy;
  return u;
}

long long exgcd(long long a, long long b, long long &x, long long &y)
{
  long long ux=1,uy=0,vx=0,vy=1,u=a,v=b,r,rx,ry,q;
  int asign=1, bsign=1;
  if(a<0) { a=-a; asign=-1; }
  if(b<0) { b=-b; bsign=-1; }
  while(v>0)
  {
    q=u/v; r=u-q*v;
    rx=ux-q*vx; ux=vx; vx=rx;  ry=uy-q*vy; uy=vy; vy=ry; 
    u=v; v=r;
  }
  x=asign*ux; y=bsign*uy;
  return u;
}

#endif
