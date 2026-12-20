(* Signed and ordinary Bernstein monomial coefficients, exact identities.
   The convex hull uses 0<=u<=1. The reciprocal identity requires 1+r != 0. *)
Module[{u,r,x,n,k,j,i,coeff,test},
 coeff[n_,i_,k_]:=Sum[(-1)^(k-j) Binomial[i,j] Binomial[n-i,k-j],{j,0,k}]/Binomial[n,k];
 test[n_,s_]:=Union[Table[
  Expand[Sum[Binomial[n,i]u^i(1-u)^(n-i) If[s,coeff[n,i,k],Binomial[i,k]/Binomial[n,k]],{i,0,n}]
   -If[s,(2u-1)^k,u^k]],{k,0,n}]];
 Print[{test[7,True],test[7,False],test[44,True],test[21,False],
   Together[x/(1+r)-x(1-r+r^2)+x*r^3/(1+r)]}]]
(* Expected {{0},{0},{0},{0},0}. *)
