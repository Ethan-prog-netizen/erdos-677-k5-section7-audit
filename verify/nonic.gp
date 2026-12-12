\\ Generator for the nonic class-number certificate. Not a GRH assumption:
\\ demand an explicit generator with the correct integral ideal for each prime.
default(recover,0);
default(nbthreads,1);
default(parisize,128000000);
must(x,s)=if(!x,error(s));
{
  my(f=y^9-3*y^8-6*y^6-14*y^5+168*y^4+312*y^3+774*y^2+1285*y+603);
  my(b=bnfinit(f,1),d=40912,ct=0,peak=0);
  must(b.sign==[3,3] && b.disc==-7684944336000000,"field");
  must((400/314)^3*9!/9^9*sqrt(abs(b.disc))<170000,"bound");
  must(polisirreducible(f),"irreducibility");
  my(z=(-1295*y^8+4971*y^7-3373*y^6+11035*y^5-8253*y^4-196223*y^3-214723*y^2-723711*y-498164)/d);
  my(g=charpoly(Mod(z,f)));
  must(g==x^9-5*x^8-37*x^7+129*x^6-74*x^5-4798*x^4-6852*x^3+10150*x^2-2266*x-298,"alternate basis");
  must(gcd(poldisc(f),poldisc(g))==abs(b.disc),"discriminants");
  forprime(p=2,170000,
    my(T=idealprimedec(b,p));
    for(i=1,#T,
      my(P=T[i],n=p^P.f);
      if(n>170000,next);
      my(w=bnfisprincipal(b,P,3),v=w[2]);
      must(#v==9 && abs(nfeltnorm(b,v))==n,"norm");
      must(idealhnf(b,P)==idealhnf(b,v),"ideal");
      my(c=Vecrev(d*lift(nfbasistoalg(b,v)),9));
      must(#c==9 && denominator(c)==1,"integrality");
      print(p," ",P.f," ",c);
      ct++;peak=max(peak,vecmax(abs(c)));
    )
  );
  print("PASS ",ct," ",peak);
}
quit(0);
