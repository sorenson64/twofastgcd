#include <iostream.h>
#include <NTL/ZZ.h>
#include "binary.h"
//#include "rskary.h"
//#include "brent.h"
//#include "lsbgcd.h"
#include "euclid.h"
#include "lreuclid.h"
#include "lehmer.h"
#include "kary.h"
#include "lskary.h"
#include "builtin.h"
#include "Timer.h"

const int bits[]={256,512,1024,2048,4096,8192,16384,32768};
const int reps[]={100,20,20,20,20,20,10,10};
const int bitslen=8;
const int inputs=10;
//const int bitslen=7;
//const int inputs=1;

typedef long (*jsalg)(const ZZ &, const ZZ &, int &);

typedef void (*gcdalg)(const ZZ&, const ZZ &, int &, int &, ZZ&);

void timeit(char name[], gcdalg a)
{
  Timer t;
  ZZ x,y,g,answer;
  long js;
  int i,j,k,iters,sbits;
  double elapsed;
  SetSeed(ZZ::zero());
  cout << endl;
  for(i=0; i<bitslen; i++)
  {
    iters=0; sbits=0;
    elapsed=0;
    for(k=0; k<inputs; k++)
    {
      RandomBits(x,bits[i]);
      RandomBits(y,bits[i]); 
      t.reset();
      t.start();
      for(j=0; j<reps[i]; j++)
      {
        (*a)(x,y,iters,sbits,g);
      }
      t.stop();
      elapsed += t.elapsed();
      //cout << g << "\t";
      GCD(answer,x,y);
      //cout << answer << endl;
      if(answer!=g) cout << "Error: answer incorrect!\n";
    }
    cout << name << "\t";
    cout.flush();
    cout << bits[i] << "\t[";
    cout << int((bits[i]*log(2))/log(10)) << "]\t";
    cout.flush();
    cout << iters/(inputs*reps[i]) << "\t";
    cout << sbits/(inputs*reps[i]) << "\t";
    cout << double(sbits)/iters << "\t";
    cout.flush();
    cout << elapsed/(inputs*reps[i]) << endl;
  }
}

int main()
{
  timeit("Builtin     ",gcd_builtin);
  /*
  timeit("Binary      ",   gcd_binary);
  timeit("LS-Binary   ",   gcd_lsbinary);
  timeit("Euclid      ",   gcd_euclid);
  timeit("LR-Euclid   ",   gcd_lreuclid);
  */
  //timeit("Lehmer      ",   gcd_lehmer);
  setk(30);
  timeit("RS-Kary(30) ",   gcd_kary);
  timeit("RS-Kary-Div(30) ",   gcd_kary_div);
  timeit("RS-Kary-Div2(30) ",   gcd_kary_div2);
  //timeit("RS-Kary-ZZ(30) ",   gcd_kary_ZZ);
  //setk(64);
  //timeit("RS-Kary-ZZ(64) ",   gcd_kary_ZZ);
  //setk(96);
  //timeit("RS-Kary-ZZ(96) ",   gcd_kary_ZZ);
  //setk(128);
  //timeit("RS-Kary-ZZ(128) ",   gcd_kary_ZZ);
  //timeit("RS-Kary-TD(18) ",   gcd_kary_td);
  setk(60);
  //timeit("RS-Kary(60) ",   gcd_kary);
  timeit("RS-Kary-Div(60) ",   gcd_kary_div);
  
  //timeit("RS-Kary-TD(60) ",   gcd_kary_td);
  r=15;
  timeit("LS-Kary(15) ",   gcd_lskary);
  timeit("LS-Kary-Div(15) ",   gcd_lskary_div);
  r=30;
  timeit("LS-Kary(30) ",   gcd_lskary);
  timeit("LS-Kary-Div(30) ",   gcd_lskary_div);
  return 0;
}
