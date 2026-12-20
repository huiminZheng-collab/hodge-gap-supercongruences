check()={
  my(H,P);
  for(i=1,2,
    H=hgminit([[3,3,4],[2,2,2,2,3]][i],[1,1,1,1,1,1]);
    P=hgmeulerfactor(H,[-1,1][i],13);
    print("degree ",poldegree(P)," P=",P);
    print("mod43 irreducible ",polisirreducible(Mod(1,43)*P));
  );
}
check();
quit()
