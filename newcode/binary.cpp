#include "ep.h"

ep binary(ep &x, ep&y, long& iters) // Uses Euclid's Algorithm
{
	ep g,t;
	iters=0;
	g=1;
	while(y(0,0)==0 && x(0,0)==0)
		{ g <<= 1; x >>= 1; y >>= 1; }
	while(y!=0 && x!=0)
	{
		iters++;
		if( x(0,0)==0 ) x >>= 1;
		else if (y(0,0)==0) y >>= 1;
		else
		{
			if(x>y) { x -= y; x>>=1; }
			else    { y -= x; y>>=1; }
		}
	}
	return(g*(x+y));
}

ep lsbinary(ep& x, ep& y, long& iters)
{
	ep t;
	int ubits,vbits,tbits,e;
	ep *u,*v,*tmp;
	long usig,tsig;

  u=&x; v=&y;
  if(*u<*v) //swap(u,v)
    {tmp=u; u=v; v=tmp;}

	iters=0;

	while(*v!=0)
	{
		iters++;

    // compute e
		ubits = u->bitlen();
		vbits = v->bitlen();
    e=ubits-vbits;

    // t:=2^e*v;
    t= *v;
    t<<=e;
    while(t>(*u)) t>>=1;

    // extract 5 most significant bits of u,t
		if(ubits>=5)
		{
			usig=(*u)(ubits-5,ubits);
			tsig=   t(ubits-5,ubits);
		}	else {
			usig=(*u)(0,5);
			tsig=   t(0,5);
		}

		if(2*tsig-usig < usig-tsig) // if(2t-u < u-t)
			{ (*u) -= (t<<1); u->abs(); } // u=2t-u
		else
			{ (*u) -= t; }                // u=u-t

    if(*u<*v) //swap(u,v)
      {tmp=u; u=v; v=tmp;}
	}
	return(*u);
}

ep brent(ep& x, ep& y, long& iters)
{
  ep *u,*v,*tmp;
  ep t;
  int e,ubits,vbits;

  u=&x; v=&y;
  if( *u < *v ) // swap(u,v)
    { tmp=u; u=v; v=tmp; }

  iters=0;
  while((*v)!=0)
  {
    iters++;

    // get the number of bits in u,v and compute e
    ubits = u->bitlen();
    vbits = v->bitlen();
    e=ubits-vbits;

    // set t:=2^e*v
    t = *v;
    t <<= e;
    while(t>(*u)) t>>=1;

    (*u) -= t;

    if( *u < *v ) // swap(u,v)
      { tmp=u; u=v; v=tmp; }
  }
	return(*u);
}
