\\ PARI/GP 2.15.5. Run with gp -q -f -s 256M check_forms.gp.
\\ Compute the ordinary fifth trace from scratch in Z[X]/(X^(p-1)-1).
\\ Deduct the odd trace proved separately, then test weight-three newforms.
\\ The final comparison also covers the twelve primes of Grenie, section 4.2.

default(breakloop,0);
ordinary5(p) = {
  my(g = znprimroot(p), a = Mod(1,p), v = vector(p-1));
  for(i = 1, p-1,
    v[i] = kronecker(1-lift(a),p);
    a *= g;
  );
  return(polcoef(Polrev(v)^5 % (x^(p-1)-1), (p-1)/2));
}

odd5(p) = {
  if(p % 4 == 3, return(0));
  forstep(a = 1, sqrtint(p), 2,
    if(issquare(p-a^2), return(p*(4*a^2-2*p)));
  );
  error("no odd component for ", p);
}

check_even5() = {
  my(S = [5,7,11,13,17,19,23,31,73,137,257,337]);
  my(P = concat(primes([3,257]), [337]));
  my(F = mfeigenbasis(mfinit([256,3,Mod(255,256)],0)));
  my(pos, neg, matches = 0, tested = 0, a, p, e, d, H, tau, E, rhs);
  for(j = 1, #F,
    a = mfcoefs(F[j],337);
    if(a[4]^2 == -8 && a[6]^2 == 16,
      if(mfparams(F[j])[1]!=256 || mfparams(F[j])[2]!=3 || mfparams(F[j])[3]!=-4,error("space"));
      print("FORM,",j,",",mfparams(F[j]),",a5=",lift(a[6]));
      if(a[6] == 4, pos = a, neg = a);
      matches++;
    );
  );
  if(matches != 2 || pos[6] != 4 || neg[6] != -4, error("orbit selection"));
  print("p,H,C_inferred,tau,E,a_p_squared,twisted_Sym2");
  for(i = 1, #P,
    p = P[i]; e = kronecker(-1,p); d = kronecker(2,p);
    H = ordinary5(p); tau = odd5(p); E = H-tau;
    a = lift(pos[p+1]^2);
    rhs = d*(a-e*p^2);
    if(a != lift(neg[p+1]^2) || rhs != E, error("mismatch at ", p));
    if(setsearch(S,p), tested++);
    print(p,",",H,",",H-2*tau,",",tau,",",E,",",a,",",rhs);
  );
  if(#P != 55 || tested != #S, error("incomplete range"));
  print("EVEN_TRACE_OK primes=",#P," Grenie_trace_set=",tested," newform_orbits=",matches);
}

check_eta_sieve()={
  my(B=20000,N=2500,A=eta(q+O(q^(N+1))),C=eta(q^4+O(q^(N+1))),D=eta(q^2+O(q^(N+1)))^12);
  my(f1=D/(A*C^5),f3=A^5*C,f5=4*D/(A^5*C),f7=-4*A*C^5,n=0,b,l=List());
  forprime(p=3,B,
    b=polcoef([f1,f3,f5,f7][1+(p%8-1)/2],p\8);
    if(b%p==0,listput(l,p);if(b!=0,error("nonzero a_p")));
    n++
  );
  if(n!=2261 || Vec(l)!=[31,2111,14591],error("sieve",l));
  print("ETA_SIEVE_OK,",n,",",Vec(l));
};
check_even5();
check_eta_sieve();
quit;
