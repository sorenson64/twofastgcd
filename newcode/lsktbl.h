// tables file for ls k-ary gcd algorithm

const int LSkmax = (1u<<8);

class LStable
{
	int kbits;
	long offset;
	long k,maxab;
	static int huge *A;
	static int huge *B;

public:
	void build(int bits=5);
	void find(unsigned long u, unsigned long v, int& a, int& b);
	long lim() { return(maxab); }
	void print(ostream&);
};

inline ostream& operator<<(ostream& os, LStable& T)
	{ T.print(os); return(os); }