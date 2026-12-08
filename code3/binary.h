

void gcd_binary(const ZZ&x, const ZZ&y, int &iters, int &sbits, ZZ&g)
{
  static ZZ u;
  static ZZ v;
  u=x; v=y;
  int num2su=MakeOdd(u);
  int num2sv=MakeOdd(v);
  int num2s=min(num2su,num2sv);
  while(!IsZero(v) && !IsZero(u))
  {
    int x=MakeOdd(u);
    x=MakeOdd(v);
    if(u>v) u-=v;
    else v-=u;
    iters++;
  }
  g=u+v;
  g <<= num2s;
}

void gcd_lsbinary(const ZZ&x, const ZZ&y, int &iters, int &sbits, ZZ&g)
{
  static ZZ u;
  static ZZ v;
  static ZZ t;
  u=x; v=y;
  while(!IsZero(v) && !IsZero(u))
  {
    if(u<v) swap(u,v);
    int ulen=NumBits(u);
    int vlen=NumBits(v);
    t=v<<(ulen-vlen);
    if(u<t) {t-=u; swap(u,t); }
    else u-=t;
    iters++;
  }
  g=u+v;
}
  
