#include "ep.h"
#include <fstream.h>
#include "/include/timer.h"

#include "gcd.h"

//extern unsigned _stklen = 64000u;

int main()
{
	ep x,y,u,v,g;
	timer t;
	long looptot,loopcnt;
	long iters,num=10;
	const int la[] = {25,50,100,250,500,1000,2000,4000};
	const int lalen=8;
	int lalow,lahigh;
	long l;

	for(int i=0; i<lalen; i++)
		cout << i << ':' << la[i] << "  ";
	cout << endl;
	cout << "Enter low and high digit indices: ";
	cin >> lalow >> lahigh;

	int a,bits=0;
	cout << "Choose an Algorithm: \n";
	for(int n=0; n<numalg; n++)
		cout << n << alg[n] << endl;
	cin >> a;
	if(a==4 || a==5 || a==9)
	{
		cout << "Number of bits in k: ";
		cin >> bits;
		filenm[a][5]='0'+bits/10;
		filenm[a][6]='0'+bits%10;
	}

	//if(a==4) T.build(bits);
	//if(a==5) LST.build(bits);

	ofstream outfile(filenm[a],ios::out);

	for(int j=lalow; j<=lahigh; j++)
	{
		l=la[j];
		looptot=0;
		iters = (1000-1)/l +1;
                //iters=1;
		t.reset();
		for(int k=0; k<num; k++)
		{
			x.rand(l); y.rand(l);
			t.start();
			for(int i=0; i<iters; i++)
			{
				u=x; v=y;
				g=callgcd(u,v,a,bits,loopcnt);
			}
			looptot += loopcnt;
			t.stop();
			outfile << " GCD = " << g
							<< " " << t.elapsed() << " " << loopcnt << endl;
			cout << " GCD = " << g
							<< " " << t.elapsed() << " " << loopcnt << endl;
		}
	outfile.precision(5);
	outfile << "Digits: " << l
					<< " Avg. time: " << t.elapsed()/(num*iters)
					<< " Avg. iters: " << ((double) looptot)/num << endl;
	cout.precision(5);
	cout << "Digits: " << l
					<< " Avg. time: " << t.elapsed()/(num*iters)
					<< " Avg. iters: " << ((double) looptot)/num << endl;
	}
  return(0);
}
