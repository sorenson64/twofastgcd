#include "ep.h"
#include "gcd.h"

int k;
ep R,Q;

void multiprec(ep& U, ep& V)
{
  long u,v,r,q,t; /* u=xU+yV, v=xprevU+yprevV */
  {
    int right=U.bitlen()+1, left=right-k;

    u=U.getbits(left,right);
    v=V.getbits(left,right);
  }
  long x=0, y=1, xprev=1, yprev=0;
  long xprev2,yprev2;
  int done=0, i=0;

  while(!done)
  {
    //cout << "  Iteration#" << i << endl;
    //cout << "    u=" << u << " xprev,yprev=" << xprev <<" "<< yprev << endl;
    //cout << "    v=" << v << " x,y=" << x <<" "<< y << endl;

    q=u/v;
    //cout << "  q=" << q << endl;

    xprev2=xprev; xprev=x; x = xprev2 - q*xprev;
    yprev2=yprev; yprev=y; y = yprev2 - q*yprev;
    r=u-q*v; u=v; v=r;
    i++;

    if(i%2==0)
      done = ( v < -x || u-v < y-yprev ) ;
    else
      done = ( v < -y || u-v < x-xprev ) ;
  }

  R=xprev2*U+yprev2*V;
  Q=xprev*U+yprev*V;

  U=R; V=Q;
}

ep lehmer2(ep& U, ep& V, int bits, long& iters)
{
  iters=0;
  k=bits;

  if(U<V) { R=U; U=V; V=R; }
  while(V!=0)
  {
    iters++;
    //cout << "Iteration #" << iters ;
    //cout << " U,V=" << U << V << endl;

    if(U.bitlen()-V.bitlen()<=k/2 && V.bitlen()>k/2)
      multiprec(U,V);

    ep::div(U,V,Q,R);
    // R = U%V; Q=U/V;
    //cout << " Q,R="<<Q<<R<<endl;
    U=V; V=R;
  }

  //cout << "GCD=" << U << endl;
  return(U);
}
