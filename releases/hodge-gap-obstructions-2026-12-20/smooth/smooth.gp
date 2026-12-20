/* Local factors in ascending order. No call to the digit operator. */
checksmooth()={
  my(sets=[[2,2],[3],[4],[6],[2,2,2],[2,3],[2,4],[3,4],[5],[8],[12],[2,2,2,2,2],[2,5],[2,2,2,2,3],[3,3,4],[7],[9],[2,2,2,2,2,2,2],[2,2,2,2,2,2,2,2],[15]],a,d,H,P,n=0);
  if(Vecrev(1+3*x+2*x^2)!=[1,3,2],error("coefficient order"));
  for(i=1,#sets,
    a=sets[i];d=sum(j=1,#a,eulerphi(a[j]));
    H=hgminit(a,vector(d,j,1));
    forprime(p=3,13,
      if(prod(j=1,#a,a[j])%p,
        P=hgmeulerfactor(H,-1,p);
        if(poldegree(P)!=d,error("degree"));
        print([a,p,Vecrev(P)]);n++)));
  print("END ",n);
}
checksmooth();
quit()
