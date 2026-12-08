#include <iostream.h>
#include <NTL/ZZ.h>
#include "binary.h"
#include "rskary.h"
#include "euclid.h"
#include "lreuclid.h"
#include "builtin.h"
#include "Timer.h"

const int bits[]={12,24,36,256,512,1024,2048,4096,8192};
const int reps[]={1,1,1};
const int bitslen=3;
const int inputs=10;

typedef long (*jsalg)(const ZZ &, const ZZ &, int &);

void timeit(char name[], jsalg a)
{
  Timer t;
  ZZ x,y;
  long js;
  int i,j,k,iters;
  double elapsed;
  SetSeed(ZZ::zero());
  cout << endl;
  for(i=0; i<bitslen; i++)
  {
    iters=0;
    elapsed=0;
    for(k=0; k<inputs; k++)
    {
      RandomBits(x,bits[i]);
      RandomBits(y,bits[i]-1); y<<=1; y++; //make sure y is odd!
cout << "Inputs: " << x << " " << y << endl;
      t.reset();
      t.start();
      for(j=0; j<reps[i]; j++)
      {
        js=(*a)(x,y,iters);
      }
      t.stop();
      elapsed += t.elapsed();
      cout << "Answer: " << js << endl;
      if(js!=Jacobi(x,y)) cout << "Error: answer incorrect!\n";
      cout << "Correct answer: " << Jacobi(x,y) << endl;
    }
    cout << name << "\t";
    cout << bits[i] << "\t";
    cout << iters/(inputs*reps[i]) << "\t";
    cout << elapsed/(inputs*reps[i]) << endl;
  }
}

int main()
{
//  timeit("Builtin",jacobi_builtin);
  setk(6);
  timeit("RS Kary (5)",jacobi_rskary);
//  timeit("Binary",jacobi_binary);
//  timeit("Euclid",jacobi_euclid);
//  timeit("LR-Euclid",jacobi_lreuclid);
  return 0;
}
