// k-ary algorithm
#include "ep.h"
#include "primelst.h"
#include "karytbl.h"
#include "td.h"

#include "timer.h"

inline void readln()
	{ char c; cin.get(c); }

int v2(unsigned long y) // returns e such that 2^e || x
{
	int cnt=0;
	unsigned long x=y;
	while((x&1ul)==0 && cnt<32) { cnt++; x >>= 1; }
	//cout << "In v2: " << x << " " << y << " " << cnt;
	return(cnt);
}

ep kary(ep& u, ep& v, int kbits)
{
	int a,b;

	table T(kbits);

	ep g = oddify(u,v);

	ep origu(u);
	ep origv(v);

	unsigned long uk,vk;
	int ubits,vbits;
	ep t;

	while(u!=0 && v!=0)
	{
		uk=u(0,kbits-1); ubits=v2(uk); if(ubits>kbits) ubits=kbits;
		vk=v(0,kbits-1); vbits=v2(vk); if(vbits>kbits) vbits=kbits;
		if(ubits>0)      u >>= ubits;
		else if(vbits>0) v >>= vbits;
		else if(u>v)
		{
			T.findab(uk,vk,a,b);
			ep::mult(u,a,u);  // t=a*u;
			u+=b*v; u.abs();  // t = abs(a*u - b*v);
			if(u(0,kbits-1)!=0)
				{ cout << "Error! t not divisible by k!\n"<<u<<endl; readln(); }
			u >>= kbits;             // t = t/k;
		}
		else
		{
			T.findab(uk,vk,a,b);
			ep::mult(v,b,v);
			v+=a*u; v.abs();
			if(v(0,kbits-1)!=0)
				{ cout << "Error! t not divisible by k!\n"<<v<<endl; readln(); }
			v >>= kbits;             // t = t/k;
		}
	}
	t=u+v;
	primelist L(T.lim()+1);

	u = origu % t;
	v = origv % t;

	if(u==0 && v==0) return(t*g);

	td(u,v,t,g,L);
	td2(t,T.lim());
	return(g*t);
}
