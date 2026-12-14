/* Exact integer check of the three-term residual for d=6.
   Output: ASD,p,N,a_p,v_p(R),leading_unit_mod_p,v_p(alpha_N),v_p(N).
   Accept only a clean run ending with ASD_OK,29. */
default(breakloop,0);

/* E_m = product (1-q^(mj)), through degree B. */
eprod(m,B)={
  my(e=1+O(q^(B+1)));
  forstep(j=m,B,m,e*=1-q^j);
  e;
};

/* D=4^6. Return B_n=D^(n-1) F(n), where F(n)=sum of alpha_k^6 for k<n. */
scaled_sum(n)={
  my(t=0,c=1);
  for(k=0,n-1,
    t=4096*t+c^6;
    c=c*(4*k+2)/(k+1)
  );
  if(type(t)!="t_INT" || c!=binomial(2*n,n),error("central coefficient"));
  t;
};

check_row(p,N,a)={
  my(D=4096,b=p*N,c=p*b,x,v,u,w,h);
  x=scaled_sum(c)-a*D^(c-b)*scaled_sum(b)+p^5*D^(c-N)*scaled_sum(N);
  if(x==0 || type(x)!="t_INT",error("bad scaled residual"));
  v=valuation(x,p);
  u=lift(Mod(x/p^v,p)/Mod(D,p)^(c-1));
  w=valuation(binomial(2*N,N),p);
  h=valuation(N,p);
  if(v<11-(p==5)+6*(w+h) || u==0,error("residual bound or unit at ",p,",",N));
  print("ASD,",p,",",N,",",a,",",v,",",u,",",w,",",h);
};

main()={
  my(B=109,e1=eprod(1,B),e2=eprod(2,B),e4=eprod(4,B),e8=eprod(8,B));
  my(f=q*e2^12+32*q^3*e2^4*e8^8,g=q*e1^8*e4^4+8*q^2*e4^12);
  my(primeset=[3,5,7,11,13,17,19,23,29,59,97,109],rows=0,p,a,ns);
  if(f!=g || [polcoef(f,3),polcoef(f,5),polcoef(f,7)]!=[20,-74,-24],
     error("weight-six eta form"));
  for(i=1,#primeset,
    p=primeset[i];
    a=polcoef(f,p);
    ns=if(p<=11,Set([1,2,4,5,p]),if(p==59 || p==97,[1,2],[1]));
    for(j=1,#ns,check_row(p,ns[j],a);rows++)
  );
  if(rows!=29,error("coverage"));
  print("ASD_OK,",rows);
};
main();
quit();
