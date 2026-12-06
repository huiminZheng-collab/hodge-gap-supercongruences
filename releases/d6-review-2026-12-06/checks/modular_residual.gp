/* Independent finite checks: p-unit tracking, pentagonal eta series, fixed-point root. */
default(breakloop,0);
FAILURES=0;
req(c,msg)={if(!c,FAILURES++;error(msg));};
euler(m,B)={my(e=1+O(q^(B+1)),k=1,a,b);while(m*k*(3*k-1)/2<=B,a=m*k*(3*k-1)/2;b=m*k*(3*k+1)/2;e+=(-1)^k*q^a;if(b<=B,e+=(-1)^k*q^b);k++);e;};
alpha(k)=binomial(2*k,k)/4^k;
ww(k)=k*(1+2*k);
hh(p,i)=sum(t=0,(p-1)/2,(ww(p*i+t)^2+7/16*ww(p*i+t))*(alpha(p*i+t)/alpha(i))^6);
flayers(p,S,N)={
 my(M=p^N,u=Mod(1,M),v=0,F=vector(S+1),tot=Mod(1,M),boundary=p,j=1,num,den,vn,vd);
 F[1]=1;
 for(k=1,p^S-1,
  num=2*k-1;den=2*k;vn=valuation(num,p);vd=valuation(den,p);
  v+=vn-vd;req(v>=0,"Nonintegral central coefficient");
  u*=Mod(num/p^vn,M)/Mod(den/p^vd,M);
  if(6*v<N,tot+=p^(6*v)*u^6);
  if(k+1==boundary,F[j+1]=lift(tot);j++;boundary*=p)
 );req(j==S+1,"Missing layer");F;
};
run_checks()={
 my(B=43,E1=euler(1,B),E2=euler(2,B),E4=euler(4,B),E8=euler(8,B),mf,mfalt,roots=0,residuals=0);
 for(i=1,2,
  my(p=[3,5][i],C=hh(p,0),G=(3*hh(p,2)-10*hh(p,1)+7*C)/210);
  req(lift(Mod(C,p^2))==p,"Initial moment");
  req(lift(Mod(G,p^6))==[486,9375][i],"Projected coefficient");
  print("SMALL_CERT,",p,",",lift(Mod(C,p^2)),",",lift(Mod(G,p^6)))
 );
 req(lift(Mod(sum(r=13,24,alpha(r)^6),5^7))==2*5^6,"Half-truncation counterexample");
 print("HALF_TAIL,p=5,s=2,valuation=6,unit_mod_p=2");
 mf=q*E2^12+32*q^3*E2^4*E8^8;
 mfalt=q*E1^8*E4^4+8*q^2*E4^12;
 req(mf==mfalt,"Two eta forms disagree");
 req([polcoef(mf,3),polcoef(mf,5),polcoef(mf,7)]==[20,-74,-24],"Eta normalization");
 my(plan=[[3,8],[5,6],[7,5],[11,4],[13,4],[17,3],[19,3],[23,2],[29,3],[31,3],[37,2],[41,2],[43,2]]);
 for(i=1,#plan,
  my(p=plan[i][1],S=plan[i][2],N=5*S+2,M=p^N,a=polcoef(mf,p),F=flayers(p,S,N),g,err,v,R,e);
  req((F[2]-a)%p==0,"Ordinarity comparison");
  if(a%p==0,
   req(p==23,"Unexpected nonordinary prime");e=lift(Mod(F[3]-F[2]^2,p^6));
   req(e%p^5==0,"Nonordinary first layer");print("NONORDINARY,",p,",E2_mod_p6=",e);next);
  g=Mod(a,M);for(t=1,S+2,g=Mod(a,M)-p^5/g);
  req(g^2-a*g+p^5==0,"Unit root precision");
  for(s=1,S,
   err=lift(Mod(F[s+1],M)-g*F[s]);v=if(err==0,N,valuation(err,p));
   req(v>=5*s,"Finite modular root failed");
   print("ROOT,",p,",",s,",",N,",",a,",",v,",",if(err==0,1,0));roots++);
  for(s=1,S-1,
   R=lift(Mod(F[s+2]-a*F[s+1]+p^5*F[s],M));v=if(R==0,N,valuation(R,p));
   req(v>=5*(s+1),"Finite modular residual failed");
   print("RESIDUAL,",p,",",s,",",N,",",v,",",if(R==0,1,0));residuals++)
 );
 req(roots==45&&residuals==33,"Unexpected finite coverage");
 print("MODULAR_ROOT_ROWS=",roots," MODULAR_RESIDUAL_ROWS=",residuals);
 print("MODULAR_INTERFACE_FINITE_CHECKS=OK UNIVERSAL_IDENTIFICATION=UNPROVED");
};
run_checks();
quit();
