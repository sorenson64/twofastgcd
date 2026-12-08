//#include "ep.h"
//#include "primelst.h"
//#include "td.h"
#include "lsktbl.h"
#include <iostream.h>

// LS K-ary table routines

class frac // reduced fraction class
{
public:
	int a;
	int b;

	frac(int x=0, int y=1) { a=x; b=y; }

	double real() { return( ((double) a)/b ); }
	static frac mediant(frac x, frac y)
	{
		frac z(x.a+y.a, x.b+y.b);
		return(z);
	}
};

void lstable::findab(unsigned long u, unsigned long v, int& a, int& b)
{ // assumes u<=v, returns a/b = u/v (roughly)
	if(v==0 || u==0) { cout << "Error - zero\n"; char c; cin>>c; }
	double x=((double) u)/v;
	int sw=u>v;
	if(sw) x=1/x;

	frac left(0,1);
	frac right(1,1);
	frac middle;

	while(left.b<=k && right.b <= k)
	{
		middle = frac::mediant(left,right);
		if(x < middle.real()) right=middle;
		else left=middle;
	}
	if(left.b>k)
		{ a=right.a; b=right.b; }
	else
		{ a=left.a; b=left.b; }

	if(a>maxab) maxab=a;
	if(b>maxab) maxab=b;

	if(sw) { int t; t=a; a=b; b=t; }
}