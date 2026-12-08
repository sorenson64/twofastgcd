#include "table.h"
#include "lsktbl.h"

ep binary(ep &x, ep&y, long& iters);
ep euclid(ep& x, ep& y, long& iters);
ep lreuclid(ep& x, ep& y, long& iters);
ep lsbinary(ep& x, ep& y, long& iters);
ep brent(ep& x, ep& y, long& iters);
ep purdy(ep& x, ep& y, long& iters);
ep lehmer(ep& x, ep& y, long& iters);
ep lehmer2(ep& x, ep& y, int bits, long& iters);

inline ep kary(ep&, ep&, int bits, long& iters)
{return(0);};
//extern table far T;

inline ep lskary(ep&, ep&, int bits, long& iters)
{return(0);};
//extern LStable far LST;

typedef char *string;

const string filenm[]=
	{"out/euc","out/lr","out/bin","out/lsb","out/k00","out/l00",
	 "out/purdy","out/lehmer","out/brent","out/L00ML"};
const string alg[]=
	{"euclid","lr euclid","binary","ls-binary","k-ary","ls-k-ary",
	 "purdy","lehmer","brent","lehmer2"};
const int numalg = 10;

inline ep callgcd(ep& x,ep& y,int a, int bits, long& iters)
{
	switch(a)
	{
		case 0: return(euclid(x,y,iters));
		case 1: return(lreuclid(x,y,iters));
		case 2: return(binary(x,y,iters));
		case 3: return(lsbinary(x,y,iters));
		case 4: return(kary(x,y,bits,iters));
		case 5: return(lskary(x,y,bits,iters));
		case 6: return(purdy(x,y,iters));
		case 7: return(lehmer(x,y,iters));
    case 8: return(brent(x,y,iters));
    case 9: return(lehmer2(x,y,bits,iters));
	}
	return(0);
}

