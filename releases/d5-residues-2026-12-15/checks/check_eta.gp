\\ PARI/GP 2.15.5, exact coefficients. No trace table is used.
default(breakloop,0);
main(B)={
  my(N=B\8+1,A=eta(q+O(q^N)),C=eta(q^4+O(q^N)),D=eta(q^2+O(q^N))^12);
  my(F=[D/(A*C^5), A^5*C, D/(A^5*C), A*C^5], s=[1,4,-2,8]);
  my(n=0,t=List(),a,r,j);
  forprime(p=3,B,
    r=p%8; j=(r+1)/2;
    a=polcoef(F[j],p\8);
    if((p+1)%s[j] || (a-(p+1)/s[j])%4,error("congruence",p));
    if(r==1,
      my(y=0);
      forstep(k=1,sqrtint(p\16),2,if(issquare(p-16*k*k),y++));
      if((a-((7-6*(-1)^((p-1)\8))*(1+p^2)+20*y))%32,error("coefficient mod 32",p))
    );
    if(a%p==0,
      if(a!=0 || p%32!=31,error("extra branch",p));
      listput(t,p)
    );
    n++
  );
  if(n!=17983 || Vec(t)!=[31,2111,14591,44159,160319],error("coverage",t));
  print("ETA_FULL_OK,",n,",",Vec(t))
};
main(200000);
quit;
