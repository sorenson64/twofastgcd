
void gcd_euclid(const ZZ&x, const ZZ&y, int &iters, int &sbits, ZZ&u)
{
  static ZZ v;
  static ZZ r;
  u=x; v=y;
  while(!IsZero(v))
  {
    QuickRem(u,v);
    swap(u,v);
    iters++;
  }
  
}



