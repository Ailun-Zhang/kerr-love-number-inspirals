(* Spatially flat matter and Lambda, H0=70 km/s/Mpc, source secondary =1.4 solar.
   Unit variance per real coordinate. The two return signs are an allowed pair.
   The argument concerns the given Gaussian observation, not a source rate. *)
Module[{v,z,t,dl,m,mt,f,t0,tl,rp,msun,k,ratio,tst,q,phi,a,x,y,s,eps,up},
dl[z_?NumericQ]:=299792458 (1+z)/(70*10^6) NIntegrate[1/Sqrt[3(1+t)^3/10+7/10],{t,0,z},WorkingPrecision->55];
v=z/.FindRoot[dl[z]==1,{z,1/5},WorkingPrecision->46];
m=14/10;mt=m/(3/10^5);q=m/mt;msun=4925490947641267/10^21;
t0=1461*mt*(1+v)/10^6;
(* The test uses two rounded-up displacements and an upper bound on emitted radiation. *)
phi[a_]:=CDF[NormalDistribution[],a];
up[s_,y_,eps_]:=Module[{x0},x0=x/.FindRoot[phi[x-s]-phi[-x-s]==phi[InverseCDF[NormalDistribution[],1/20]+eps],{x,0,10},Method->"Brent",WorkingPrecision->55];
  phi[InverseCDF[NormalDistribution[],2phi[x0]-1]+y]];
(* Exact matrix identity used by the projected likelihood test. c real after rephasing. *)
tst=Module[{c,r,w,D0,P0,P1,H,B0},r=Sqrt[1-c^2];P0={{1,0},{0,0}};P1=Outer[Times,{c,r},{c,r}];H=P1-P0;
 B0=H . Inverse[IdentityMatrix[2]-2w H];
 FullSimplify[{H . H-(1-c^2)IdentityMatrix[2],Det[IdentityMatrix[2]-2w H]-(1-4w^2(1-c^2)),B0[[1,1]]+(1-2w)(1-c^2)/(1-4w^2(1-c^2))},0<c<1&&0<w<1/2]];
{N[{v,mt,mt(1+v),m(1+v),t0,11551116/10^8*3/(2Pi msun mt(1+v))},17],tst,N[{up[1519/1000,66/1000,17/1000],up[1392/1000,56/1000,214/1000]},15]}]