// Definitions for Table 2
#include <math.h>

class table
{
	int kbits;        // The number of bits in k
	unsigned long k;
	unsigned long maxab;

	unsigned long exgcd(unsigned long,unsigned long,long&,long&);
	long res(long);
	long posres(long);

public:

	table(int bits=10);                   // Constructor
	unsigned long gcd(unsigned long);     // Returns the gcd with k
	int zerobits(unsigned long);          // Returns the number of 0 bits
	unsigned long inv(unsigned long);     // Returns the inverse mod k
	void findab(unsigned long,unsigned long,int&,int&);
	unsigned long lim();
};

inline long table::res(long x)
{
	long y=x%k;
	if(abs(y)<k/2) return(y);
	if(y>0) return(y-k);
	return(y+k);
}
inline long table::posres(long x)
{
	long y=x%k;
	if(y>=0) return(y);
	return(y+k);
}

inline table::table(int bits)
{
	kbits=bits; k=(1ul<<kbits); maxab=0;
}
inline unsigned long table::gcd(unsigned long x)
{
	int xbits=zerobits(x); return(1ul<<xbits);
}
inline unsigned long table::inv(unsigned long x)
{
	long i,n;
	unsigned long g=exgcd(x,k,i,n);
	if(g==1) return(posres(i));
	return(0);
}
inline unsigned long table::lim()
{
	return(maxab);
}