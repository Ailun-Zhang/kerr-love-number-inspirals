Module[{n=8,u,v,x,y,r,i,j,d,m,k,s,t,xx,yy,z,a,b,p,q,f,c,g,H},
 H=Flatten[Table[Binomial[n,i] Binomial[n-i,j] u^i v^j (1-u-v)^(n-i-j),{i,0,n},{j,0,n-i}]];
 c[d_,r_]:=Flatten[Table[Binomial[i,r] Binomial[j,d-r]/Binomial[n,d],{i,0,n},{j,0,n-i}]];
 Print[{Union[Flatten[Table[Expand[H.c[d,r]-Binomial[d,r]u^r v^(d-r)],{d,0,n},{r,0,d}]]],
  Union[Flatten[Table[Sum[Binomial[d,i]*Binomial[m,k-i],{i,0,d}]-Binomial[d+m,k],{d,1,15},{m,1,30},{k,0,d+m}]]],
  Together[c0/(1+z)-c0*(1-z+z^2)+c0*z^3/(1+z)]}]]
(* Expected {{0},{0},0}. Conditions u,v>=0, u+v<=1 for convexity, 1+z!=0 for the rate identity. *)
