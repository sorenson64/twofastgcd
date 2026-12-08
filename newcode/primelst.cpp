#include "primelst.h"

int primelist::list[];

primelist::primelist(int limit) // Constructor
{
	list[0]=2;  list[1]=3;  list[2]=5;  list[3]=7;  list[4]=11;
	list[5]=13; list[6]=17; list[7]=19; list[8]=23; list[9]=29;
	num=10;

	while(list[num-1]>limit) num--;

	for(int x=31; x<=limit && num<pmax; x+=2)
	{
		int prime=1;
		for(int *p=list+1; (*p)*(*p) <= x && prime!=0; p++);
			prime = x % (*p);
		if(prime!=0 && num<pmax) { list[num]=x; num++; }
	}
}

void primelist::print(ostream& os) const
{
	os << endl;
	for(int i=0; i<num; i++)
		os << list[i] << ( i%10==9 ? '\n' : ' ');
	os << endl;
}