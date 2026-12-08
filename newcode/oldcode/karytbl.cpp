#include "karytbl.h"
#include <iostream.h>

static long abs(long x)
{
	return( x>=0 ? x : -x );
}

unsigned long table::exgcd(unsigned long u,unsigned long v, long& x, long& y)
{
	long a,b,c,d,e,f;
	unsigned long r,q;

	a=1; b=0; c=0; d=1;
	while(v!=0)
	{
		r=u%v; q=u/v;
		e=a-q*c; f=b-q*d;
		u=v; a=c; b=d;
		v=r; c=e; d=f;
	}
	x=a; y=b;
	return(u);
}

int table::zerobits(unsigned long x)
{
	int z=0;

	while( (x&1ul)==0 && z<kbits ) { z++; x>>=1; }
	return(z);
}

void table::findab(unsigned long u, unsigned long v, int&a, int&b)
{
	long s=sqrt(k)+3;
	long double t = ((long double) inv(v)) * ((long double) u);
	long q=t/k;
	unsigned long x = t-((long double) q)*k; // x=u*vinv mod k

	//if( t!= ((long double) q) * k + x )
	//	{ cout << "Error in findab!\n"; char c; cin>>c; }

	long u0=k,u1=posres(x),u2,b0=0,b1=1,b2;
	// Invariant: bi*x=ui mod k
	while( !(abs(res(u1))<=s && abs(res(b1))<=s) )
	{
		//cout << u0 << " " << u1 << endl;
		//cout << b0 << " " << b1 << endl;
		q=u0/u1;
		u2=u0-q*u1;
		u0=u1; u1=u2;
		b2=b0-q*b1;
		b0=b1; b1=b2;
	}

	a=res(b1);
	b=res(-u1);

	//t=((long double)u)*a + ((long double)v)*b ;
	//q=t/k;
	//if( t != ((long double) q)*k )
	//	{ cout << "Error in findab!\n"; char c; cin>>c; }

	if(abs(a)>maxab) maxab=abs(a);
	if(abs(b)>maxab) maxab=abs(b);
}