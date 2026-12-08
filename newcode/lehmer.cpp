#include "ep.h"
#include "gcd.h"

#include <iostream.h>

const int false=(1!=1);
const int true= !false;

inline void msd(const ep& x, const ep& y, long& xhat, long& yhat)
{
	int xlen = x.bitlen();
	int ylen = y.bitlen();
	int maxlen = xlen>ylen?xlen:ylen;
	int low = maxlen-epBaseBits;
	if(low<0) low=0;

	xhat = x(low,maxlen+1);
	yhat = y(low,maxlen+1);
}

void swap(ep& x, ep& y)
{
	ep t(x);
	x=y; y=t;
}

ep lehmer(ep& x, ep& y, long& iters)
{
	Boolean finished=false, done;
	long xhat,yhat;
	ep r;

	iters=0;

	do
	{
		if(x<y) swap(x,y);

		// Step L1

		if(y.bitlen()<=epBaseBits)
		{
			long iter2=0;
			r=euclid(x,y,iter2);
			iters+=iter2;
			return(r);
		}

		iters++;
		msd(x,y,xhat,yhat);

		long A=1, B=0, C=0, D=1, q,t;
		done=false;
		while(!done)
		{
			//cout << A <<" "<<B<<" "<<C<<" "<<D<<endl;
			// Step L2
			if( yhat+C==0 || yhat+D==0 )
				done=true;
			else if( (q=(xhat+A)/(yhat+C)) == (long)((xhat+B)/(yhat+D)) )
			{
				t=A-q*C; A=C; C=t;
				t=B-q*D; B=D; D=t;
				t=xhat-q*yhat; xhat=yhat; yhat=t;
			}
			else
				done=true;
		}

		if(B==0)
		{
			r=x%y; x=y; y=r;
		}
		else
		{
			r=A*x+B*y;
			y=C*x+D*y;
			x=r;
		}
	}
	while(!finished);
	return(x);
}