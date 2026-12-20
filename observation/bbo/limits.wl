(* Independent numerical intervals, using rounded bounds with one extra 10^-5 guard.
   Unit real Gaussian quadratures. Conditional angles are bounded by centered normals.
   Spin changes are within 1e-5; no deformation of the dimensionless profile. *)
Module[{z,p,t,q,r,k,sign,L,x,act,alpha,beta,w,j,find,measure,alias,band,d,s,e,ext,spec},
 q[x_]:=CDF[NormalDistribution[0,1],-x];
 measure[{k_,n_,d_,b_,s_}]:=Module[{f=2 n q[k],h=(197s/100+b)/d},
   {1-f-2q[197/100],h,1-f-2q[(89d/100-197s/100-2b)/s],1-f-q[(988d/1000-197s/100-2b)/s]}];
 spec=measure/@{{11/2,854,8151/1000,10012/10000,10703/10000},
     {111/20,3598,8969/1000,10605/10000,10708/10000},
     {111/20,2466,75958/10000,12028/10000,10732/10000}};
 ext[S_,E0_,r_]:=Module[{v},v=x/.FindRoot[q[S-x]-q[S+x]==q[InverseCDF[NormalDistribution[],95/100]-r],{x,0,10},WorkingPrecision->45,Method->"Brent"];
 q[-InverseCDF[NormalDistribution[],1-2q[v]]-E0]];
 band=ext[1519/1000,66/1000,17/1000];
 alias=ext[Sqrt[(1519/1000)^2+(57/100)^2],Sqrt[(66/1000)^2+(31/1000)^2],17/1000];
 L=10^-5(1042/1000 235242/10000+19*9992/100000);
 r=270001/10^7;
 {N[spec,15],N[{band,alias,L,2L/((1-r)*(1-r-L))},16],
  FullSimplify[2(1-Cos[x])-4 Sin[x/2]^2,Element[x,Reals]],
  (* v is the weighted infinitesimal signal after projecting out s1-s2. *)
  Expand[alpha x+beta x-(alpha+beta)x]}
]
