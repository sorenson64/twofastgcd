
long jacobi_builtin(const ZZ&x, const ZZ&y, int & iters)
{
  iters=0;
  return Jacobi(x,y);
}

void gcd_builtin(const ZZ&x, const ZZ&y, int &iters, int &sbits, ZZ&g)
{
  iters=0;
  GCD(g,x,y);
}

