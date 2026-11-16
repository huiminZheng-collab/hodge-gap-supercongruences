/* Exact rational-function checks for centered tail reflection, 2026-11-16.
   This checks the new algebraic bridge using the previously proved carry-free
   identity f_0(-p/2-X)=(-1)^n f_n(X) and the exact adjacent-block quotient.
   It is a finite symbolic verification, not a proof for arbitrary prime p.
   Run: gp -q -f work/brainstorm_20261116_d2.gp
*/

alpha(k) = binomial(2*k,k)/4^k;

rawtail(p,t,X) = {
  my(n=(p-1)/2, z=alpha(t)/p);
  for(i=1,t,
    if(i!=n+1, z *= 1 + 2*X/(2*i-1));
    z /= 1+X/i;
  );
  return(z);
};

blockshift(p,X) = {
  my(n=(p-1)/2, g=1);
  for(i=1,p, if(i!=n+1,g*=2*X+2*i-1));
  for(i=1,p-1,g/=2*X+2*i);
  return(g);
};

freepoly(p,t,X) = {
  my(v=alpha(t));
  for(i=1,t,v*=(1+2*X/(2*i-1))/(1+X/i));
  return(v);
};

check_reflection() = {
  my(cnt=0, shifts=0);
  forprime(p=3,31,
    my(n=(p-1)/2, X=x, g=blockshift(p,X));
    for(r=0,4,
      if(subst(g,x,p*r) != alpha(p*(r+1))*alpha(r)/(alpha(p*r)*alpha(r+1)),
        error("adjacent quotient failure p=",p," r=",r));
      shifts++;
    );
    for(t=n+1,p-1,
      my(it=p+n-t);
      my(lhs=(-1)^n*freepoly(p,n,X+p)*g*rawtail(p,it,-3*p/2-X));
      my(rhs=(-1)^(n+1)*rawtail(p,t,X));
      if(lhs != rhs,error("exact tail rational-function identity failed p=",p," t=",t));
      cnt++;
    );
  );
  print("GP_RATIONAL_FUNCTION_TAIL_REFLECTION=",cnt," EXACT_ADJACENT_QUOTIENT=",shifts," FAILURES=0");
};

check_centered_bridge() = {
  my(identities=0,endpoint=0);
  for(d=2,12,
    foreach([-1,1],eps,
      for(m=0,9,
        if((-1)^m == (-1)^d*eps,
          my(P=(1+2*x)^d*(x+3/4)^m, R=(x-1/4)^m);
          my(T=x^d*R-eps*(x+1/2)^d*subst(R,x,x+1));
          if(T != eps/2^d*(subst(P,x,-1/2-x)-P),error("centered bridge failure"));
          my(Javg=(P+subst(P,x,-1/2-x))/2);
          my(C=subst(Javg,x,(y-1)/4));
          for(k=0,poldegree(C),if(k%2 && polcoef(C,k)!=0,error("even-center failure")));
          my(Q=sum(k=0,poldegree(C)\2,polcoef(C,2*k)*(1+8*x)^k));
          if(subst(Q,x,x+2*x^2)!=Javg,error("w-basis reconstruction failure"));
          for(qi=0,max(0,poldegree(Q)),
            my(qden=denominator(polcoef(Q,qi)));
            if(qden != 2^valuation(qden,2),error("unexpected odd denominator"));
          );
          identities++;
          foreach([1,2,3,5,7,11,19],N,
            my(S=sum(k=0,N-1,subst(T,x,k)*alpha(k)^d*eps^k));
            my(B=-eps^N*N^d*alpha(N)^d*subst(R,x,N));
            if(S!=B,error("endpoint identity failure d=",d," eps=",eps," m=",m," N=",N));
            endpoint++;
          );
        );
      );
    );
  );
  print("GP_CENTERED_POLYNOMIAL_IDENTITIES=",identities," GP_EXACT_ENDPOINT_IDENTITIES=",endpoint," FAILURES=0");
};

check_reflection();
check_centered_bridge();
quit(0);
