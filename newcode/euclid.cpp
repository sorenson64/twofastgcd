#include "ep.h"

ep euclid(ep& x, ep& y, long& iters)
{
	ep r;
	iters=0;
	while(y!=0)
		{ r=x%y; x=y; y=r; iters++; }
	return(x);
}

ep lreuclid(ep& x, ep& y, long& iters)
{
	ep r;
	iters=0;
	while(y!=0)
	{
		r = x % y;
		x = y;
		if(r <= (y >> 1)) y=r;
		else y -= r;
		iters++;
	}
	return(x);
}

