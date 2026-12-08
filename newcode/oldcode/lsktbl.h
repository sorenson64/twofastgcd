// tables file for ls k-ary gcd algorithm

class lstable
{
	int kbits;
	long k,maxab;

//	void long exgcd(long, long, long&, long&, long&);

public:
	lstable(int bits=5) { kbits=bits; k=(1ul<<kbits); maxab=0; }
	void findab(unsigned long u, unsigned long v, int& a, int& b);
	long lim() { return(maxab); }
};