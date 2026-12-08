
static void fraction(long i, long k, int& den, int& num)
{
	long u,v,r,q;
	long a,b,c,d,e,f;

	u=k*k;
		a=1; b=0;
	v=i;
		c=0; d=1;
	while((abs(d)<=k && abs(c)<=k) && v!=0)
	{
		r = u%v; q = u/v;
		e = a-q*c; f = b-q*d;

		u=v; a=c; b=d;
		v=r; c=e; d=f;

	}
	den=abs(a); num=abs(b);
	if(abs(d)<=k && abs(c)<=k && d*c!=0) { den=abs(c); num=abs(d); }
}
