#include "ep.h"
#include "td.h"
#include "lsktbl.h"
#include <iostream.h>

LStable LST;

ep lskary(ep& u,ep& v, int kbits, long& iters)
{
	iters=0;

	ep g(oddify(u,v));

	ep origu(u);
	ep origv(v);
	ep t;
	ep *large, *small;
	int llen, slen;
	unsigned long tsig,lsig;
	int a,b;

	while(u!=0 && v!=0)
	{
		iters++;

		if(u>v) { large = &u; small = &v; }
		else    { large = &v; small = &u; }

		llen = large->bitlen();
		slen = small->bitlen();

		t = (*small) << llen-slen;
		while(t>(*large)) t>>=1;

		//cout << u << v << t;

		if(llen>=2*kbits)
		{
			tsig = t(llen-2*kbits, llen+1);
			lsig = (*large)(llen-2*kbits, llen+1);
		}
		else
		{
			tsig = t(0,llen+1);
			lsig = (*large)(0,llen+1);
		}

		LST.find(tsig,lsig,b,a);

		//cout << a << b;
		//char c; cin >> c;

		ep::mult( *large, a, *large);
		//(*large) = a*(*large);
		(*large) -= b*t;
		large->abs();
	}
	t=u+v;
	u=origu%t;
	v=origv%t;

	if(u==0 && v==0) return(t*g);

	primelist P(LST.lim()+1);

	td(u,v,t,g,P);
	td2(t,LST.lim()+1);
	return(g*t);
}