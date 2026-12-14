/* Small exact-integer cross-check of the two alternating recursions.
   No matrix or interpolation code is used. */
default(breakloop,0);

req(ok,msg)={if(!ok,error(msg));};
etaprod(d,n)={my(e=1+O(q^(n+1)));forstep(i=d,n,d,e*=1-q^i);e;};
tr3(p)={
  for(a=1,sqrtint(p),
    if((p-a^2)%2==0 && issquare((p-a^2)/2),
      return((-1)^((p-1)/2)*(4*a^2-2*p))));
  error("missing quadratic representation");
};
tr5(p)={
  my(g=znprimroot(p),ell=vector(p),v=0);
  for(i=0,p-2,ell[1+lift(g^i)]=i);
  for(j=2,p-1,v+=I^((ell[1+j]+ell[1+((1-j)%p)])%4));
  req(norm(v)==p,"Jacobi norm");
  2*real(v^2);
};
rootsum(t,p)={
  my(x=Mod(t,p^40));
  for(i=1,22,x=t-p^2/x);
  req(x^2-t*x+p^2==0,"Hensel");
  x;
};
prefix(n,d)={
  my(v=vector(n),D=4^d,B=0,c=1);
  for(j=0,n-1,
    B=D*B+(-1)^j*c^d*if(d==5,4*j+1,1);
    v[j+1]=B;
    c=c*(4*j+2)/(j+1));
  req(c==binomial(2*n,n),"central recurrence");
  v;
};
one(p,d)={
  my(split=if(d==3,p%8==1||p%8==3,p%4==1),step=if(split,p,p^2),M=p^40);
  my(L=if(split,if(d==3,rootsum(tr3(p),p),p*rootsum(tr5(p),p)),Mod(p^(d-1),M)));
  my(E=if(split,d,if(d==3,5,8)),D=Mod(4^d,M),qv,rows=0,a,b,c,u,X,n,ix,loss,first=-1);
  qv=prefix(step*7,d);
  for(m=1,7,for(h=0,m%2,
    n=if(h,(m+1)/2,m); ix=n-h;
    a=if(h,(step*m+1)/2,step*m);
    c=binomial(2*ix,ix);
    X=lift(qv[a]/D^(a-1)-L*qv[n]/D^(n-1));
    loss=E+d*valuation(m*c,p);
    req(loss<40 && X%p^loss==0,"recursion");
    b=m*c/p^valuation(m*c,p);
    u=lift(Mod(X/p^loss,p)*(-1)^ix*4^(ix*d)/Mod(b,p)^d*if(h,if(d==5,32,-8),-1));
    if(first<0,first=u,req(first==u,"leading digit"));
    if(m==1 && h && d==5 && p==3,req(X%3^9==6561,"p=3"));
    if(m==1 && h && d==5 && p==5,req(X%5^6==6250,"p=5"));
    rows++
  ));
  print("ALT,",p,",",d,",",step,",",E,",",first,",",rows);
  rows;
};
main()={
  my(et=q*etaprod(1,17)^2*etaprod(2,17)*etaprod(4,17)*etaprod(8,17)^2,n=0);
  req(polcoef(et,11)==14 && polcoef(et,17)==2,"eta signs");
  forprime(p=3,23,n+=one(p,3)+one(p,5));
  req(n==176,"coverage");
  print("ALTERNATING_GP_OK,",n);
};
main();
quit();
