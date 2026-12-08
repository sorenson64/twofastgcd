/******************************************************************************/
/* EP Register Class Definitions */
//#define EPDYNAMIC

#include <iostream.h>
#include <math.h>

//** Constants

const int epBaseBits = 15;
const unsigned long epBase = (1ul<<epBaseBits);

const int epMaxLen = 250;

//** Type Declarations

typedef int Boolean;
typedef unsigned int epDigit;

class iostat
{
  public:
  int bsize;   // block size in digits
  int bpl;     // blocks per line
  char term;   // terminator character
  int base;    // radix for io (normally 10)
  Boolean sign;// eplicit + output for positive numbers?
  int maxdigits;// max number of digits for io

  iostat(int b=10)
  {
    bsize=5; bpl=10; term=';';
		base=b; sign=1; maxdigits=500;
  }
};

//** ep class declaration

class ep
{
//** data members

  int sign;
	int len;
#ifdef EPDYNAMIC
	epDigit far *val;
#else
	epDigit val[epMaxLen];
#endif

public:

  static iostat io;

//** member functions

	//* constructors and destructor

#ifdef EPDYNAMIC
	ep(int x=0)
	{
		val = new epDigit[epMaxLen];
		if(val==NULL) { cout << "Heap space exhausted\n"; char c; cin.get(c); }
		this->copy(x);
	}
	ep(const ep& x)
	{
		val = new epDigit[epMaxLen];
		if(val==NULL) { cout << "Heap space exhausted\n"; char c; cin.get(c); }
		this->copy(x);
	}
	~ep() { delete[] val; }
#else
	ep(int x=0) { this->copy(x); }
	ep(const ep& x) { this->copy(x); }
#endif


  //* assignment operator

  void operator=(int x)       { this->copy(x); }
  void operator=(const ep& x) { this->copy(x); }

  //* misc routines

  void dump(ostream&) const;
  void shift(int);
  inline void fix();
  void neg() { sign= -sign; }
  void abs() { sign= len>0 ? 1 : 0; }
  long double real() const;

  //* bit operations

  void bitshift(int);
  int bitlen() const;
  unsigned long getbits(int,int) const;
  unsigned long operator() (int lo, int hi) const
    { return(this->getbits(lo,hi)); }
  epDigit operator[] (int i) const
    { return( (i>0 && i<len)? val[i] : 0 ); }

  //* copying routines

  void copy(const ep&);
  void copy(int);

  //* comparisons

  static int cmp(const ep&,const ep&);

  //* add and subtract routines

  void add(int);
  void add(const ep&);

  void sub(int);
  void sub(const ep&);

  //* multiplication routines

  static void mult(const ep&, int, ep&);
  static void mult(const ep&, const ep&, ep&);

  //* division routines

  static void div(const ep&, int, ep&, int&);
  static void div(const ep&, const ep&, ep&, ep&);

  //* io operators

  friend ostream& operator<<(ostream&, const ep&);
  friend istream& operator>>(istream&, ep&);

	//* random number generator

	void rand(int digits,int base=10);
};

/******************************************************************************/
/** Overloaded Operators **/

// Addition and Subtraction

// +

inline ep operator+(const ep& a, const ep& b)
  { ep x(a); x.add(b); return(x); }
inline ep operator+(const ep& a, int b)
  { ep x(a); x.add(b); return(x); }
inline ep operator+(int a, const ep& b)
  { ep x(b); x.add(a); return(x); }

// -

inline ep operator-(const ep& a, const ep& b)
  { ep x(a); x.sub(b); return(x); }
inline ep operator-(const ep& a, int b)
  { ep x(a); x.sub(b); return(x); }
inline ep operator-(int a, const ep& b)
  { ep x(b); x.neg(); x.add(a); return(x); }

// unary -

inline ep operator-(const ep& a)
  { ep x(a); x.neg(); return(x); }

// ++, --

inline ep operator++(ep& a)
  { a.add(1); return(a); }
inline ep operator--(ep& a)
  { a.sub(1); return(a); }

// Multiplication

inline ep operator*(const ep& a, const ep& b)
  { ep x; ep::mult(a,b,x); return(x); }
inline ep operator*(const ep& a, int b)
  { ep x; ep::mult(a,b,x); return(x); }
inline ep operator*(int a, const ep& b)
  { ep x; ep::mult(b,a,x); return(x); }

// Division and Mod

inline ep operator/(const ep& a, const ep& b)
  { ep q,r; ep::div(a,b,q,r); return(q); }
inline ep operator%(const ep& a, const ep& b)
  { ep q,r; ep::div(a,b,q,r); return(r); }
inline ep operator/(const ep& a, int b)
  { ep q; int r; ep::div(a,b,q,r); return(q); }
inline int operator%(const ep& a, int b)
  { ep q; int r; ep::div(a,b,q,r); return(r); }

// Comparisons: ==,>=,<=,!=,>,<

inline int operator==(const ep& a, const ep& b)
  { return(ep::cmp(a,b)==0); }
inline int operator>=(const ep& a, const ep& b)
  { return(ep::cmp(a,b)>=0); }
inline int operator<=(const ep& a, const ep& b)
  { return(ep::cmp(a,b)<=0); }
inline int operator!=(const ep& a, const ep& b)
  { return(ep::cmp(a,b)!=0); }
inline int operator>(const ep& a, const ep& b)
  { return(ep::cmp(a,b)>0); }
inline int operator<(const ep& a, const ep& b)
  { return(ep::cmp(a,b)<0); }

// Assignment Operators: +=, -=, *=, /=, %=

inline void operator+=(ep& a, const ep& b) { a.add(b); }
inline void operator+=(ep& a, int b)       { a.add(b); }

inline void operator-=(ep& a, const ep& b) { a.sub(b); }
inline void operator-=(ep& a, int b)       { a.sub(b); }

inline void operator*=(ep& a, const ep& b) { ep::mult(a,b,a); }
inline void operator*=(ep& a, int b)       { ep::mult(a,b,a); }

inline void operator/=(ep& a, const ep& b) { a = a/b; }
inline void operator/=(ep& a, int b)       { a = a/b; }

inline void operator%=(ep& a, const ep& b) { a = a%b; }
inline void operator%=(ep& a, int b)       { a = a%b; }

// Bit operators

inline ep operator<<(const ep& a, int x)
{
  ep t(a);
  t.shift(x/epBaseBits);
  t.bitshift(x%epBaseBits);
  return(t);
}
inline ep operator>>(const ep& a, int x)
{
  ep t(a);
  t.shift(-(x/epBaseBits));
  t.bitshift(-(x%epBaseBits));
  return(t);
}
inline void operator<<=(ep& a,int x)
{
  a.shift(+(x/epBaseBits));
  a.bitshift(+(x%epBaseBits));
}
inline void operator>>=(ep& a,int x)
{
  a.shift(-(x/epBaseBits));
  a.bitshift(-(x%epBaseBits));
}

/******************************************************************************/
/** Math library functions **/

inline ep abs(const ep& x)
  { ep y(x); y.abs(); return(y); }

inline ep sqr(const ep& x)
  { ep y; ep::mult(x,x,y); return(y); }

inline double log(const ep& x)
  { return(log((double)x.real())); }

inline double log10(const ep& x)
  { return(log10((double)x.real())); }

ep operator^(const ep&,int); // exponentiation operator

