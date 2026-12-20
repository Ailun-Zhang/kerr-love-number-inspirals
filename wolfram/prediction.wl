(* Both grids, outward-rounded norms. Unit-variance independent real quadratures.
   At a given true calibration an indistinguishable pair bounds worst-case success. *)
Module[{g=NormalDistribution[0,1],phi,pp,alpha,v,bound,t,strip,ct,hi,check,mu,q,w,c},
 phi[x_]:=CDF[g,x];pp=InverseCDF[g,1/20];
 strip[s_,e_,d_]:=Module[{a,z,u},a=phi[pp+d];
     u=z/.FindRoot[phi[z-s]-phi[-z-s]==a,{z,0,Max[10,s+d+8]},Method->"Brent",WorkingPrecision->52];
     N[phi[InverseCDF[g,2phi[u]-1]+e],16]];
 hi[l_]:=N[phi[InverseCDF[g,phi[pp+194l/1000]Exp[(1034l/1000)^2/2]]+42l/1000],18];
 ct={{9888/10^6,793/10^6,5070/10^5,9446/1000},
 {21136/10^5,568/10^5,5486/10^5,6322/1000},
 {79465/10^5,2087/10^5,6067/10^5,3960/1000},
 {324596/10^5,9629/10^5,7690/10^5,1}};
 check=Table[strip@@(q[[4]]*q[[1;;3]]),{q,ct}];
 {hi/@{19/20,1,21/20},strip@@(19/20*{1034/1000,42/1000,194/1000}),check,
  N[phi[pp+1152/1000],15],N[phi[pp+11512/10000],15]}]