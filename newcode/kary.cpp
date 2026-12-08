// k-ary algorithm
#include "ep.h"
#include "table.h"
#include "td.h"

#include "/include/timer.h"

inline void readln()
	{ char c; cin.get(c); }

int v2(unsigned long y) // returns e such that 2^e || x
{
	int cnt=0;
	unsigned long x=y;
	while((x&1ul)==0 && cnt<epBaseBits) { cnt++; x >>= 1; }
	//cout << "In v2: " << x << " " << y << " " << cnt;
	return(cnt);
}

table T;

ep kary(ep& u, ep& v, int kbits, long& iters)
{
	int a,b;
	timer tm;

	tm.start();
	//cout << "Precomp "<< tm << endl;

	T.build(kbits);
	//cout << "Prime List " << tm << endl;
	primelist L(T.lim()+1);
	//cout << "TD " << tm << endl;

	ep g(oddify(u,v));

//	ep origu(u);
//	ep origv(v);

	td1(u,v,g,L);
	//cout << "Main " << tm << endl;

	unsigned long uk,vk;
	int ubits,vbits;
	ep t;

	iters=0;

	while(u!=0 && v!=0)
	{
		iters++;
		uk=u(0,kbits-1); ubits=v2(uk); if(ubits>kbits) ubits=kbits;
		vk=v(0,kbits-1); vbits=v2(vk); if(vbits>kbits) vbits=kbits;
		//cout << u << uk << endl << v << vk << endl << endl;
		if(ubits>0)      u >>= ubits;
		else if(vbits>0) v >>= vbits;
		else if(u>v)
		{
			T.find(uk,vk,a,b);
			ep::mult(u,a,u);  // t=a*u;
			u+=b*v; u.abs();  // t = abs(a*u - b*v);
			if(u(0,kbits-1)!=0)
				{ cout << "Error! t not divisible by k!\n"<<u<<endl; readln(); }
			u >>= kbits;             // t = t/k;
		}
		else
		{
			T.find(uk,vk,a,b);
			ep::mult(v,b,v);
			v+=a*u; v.abs();
			if(v(0,kbits-1)!=0)
				{ cout << "Error! t not divisible by k!\n"<<v<<endl; readln(); }
			v >>= kbits;             // t = t/k;
		}
		//readln();
	}
	t=u+v;
/*
	//cout << "End of Main " << tm << endl;
	u = origu % t;
	v = origv % t;
	//cout << t << u << v << endl;
	if(u==0 && v==0)
		{ //cout << "End "<< tm << endl;
		 return(t*g); }
	else
		td(u,v,t,g,L);
*/
	//cout << "TD "<< tm << endl;

	td2(t,T.lim());
	//cout << "End " << tm << endl;
	return(g*t);

}
