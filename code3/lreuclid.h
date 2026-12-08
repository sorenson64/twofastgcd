

void gcd_lreuclid(const ZZ&x, const ZZ&y, int &iters, int &sbits, ZZ&u)
{
  static ZZ v;
  static ZZ r;
  u=x; v=y;
  while(!IsZero(v))
  {
    QuickRem(u,v);
    r=v-u;
    if(r<u) swap(u,r);
    swap(u,v);
    iters++;
  }
  
}

