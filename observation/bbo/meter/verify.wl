(* Independent bound evaluation. Real positive mass, 0.79999<=chi<=0.80001,
   V<=.1. Durations in units of M, fixed dimensionless shape.
   Coverage holds for independent complex measurements with unit quadrature variance. *)
Module[{x,y,t,d,om,kap,phi,ell,z0,chg,zeta,pad,f,g,rate,lim,k2,
        a,b,r,n,s,theta,m,rs,imp,clip,bb,q,sd,store,C0,gamma,crit,
        prec,pow,rej,out,geom,Dc,zz,vars,V},
  d=Sqrt[1-x^2];om=x/(1+d);kap=d/(2(1+d));phi=om*(1+d+2Log[d]);
  geom=FullSimplify[{D[om,x]-1/(d(1+d)),D[kap,x]+x/(2d(1+d)^2),
        D[phi,x]-(1+d+2Log[d])/(d(1+d))+om*x/d*(1+2/d)},
        Assumptions->0<x<1];
  (* Worst bounds for each factor separately, using the near .8 interval. *)
  a=79999/10^5;b=80001/10^5;
  rs={1/(d(1+d)),x/(2d(1+d)^2)}/.x->b;
  imp=(2*((1+60002/10^5+2Log[60002/10^5])rs[[1]]+
       om*x/d*(1+2/d))/.x->b);
  k2=Sum[2m*(191/1000 rs[[1]]+502/1000 rs[[2]])/((499/1000)^2+(m*187/1000)^2),{m,1,2}];
  lim={rs[[1]]<1042/1000,rs[[2]]<261/1000,imp<10,k2<9};
  (* Replace H logarithmic derivative by a rounded majorant. *)
  z0=270001/10^7;
  chg[V_,t_]:=V*(t 1042/1000+19)/10^5;
  Dc[t_,V_]:=2chg[V,t]/((1-z0)(1-z0-chg[V,t]));
  C0[gamma_]:=(1-gamma z0)/(1+gamma z0);
  zz=Re[(1-gamma*(x+I y))/(1+gamma*(x+I y))];

  (* Verify directly with ComplexExpand to avoid uneliminated Re/Im in real derivatives. *)
  f=Together[D[ComplexExpand[zz],gamma]+2ComplexExpand[Re[(x+I y)/(1+gamma*(x+I y))^2]]];
  clip=11/2;q[t_]:=CDF[NormalDistribution[0,1],t];
  store=Table[
    {n,r,sd}=s;bb=10012/10000;
    prec=1-2n q[-clip]-2q[-197/100];
    pow=1-2n q[-clip]-2q[-(89r/100-197sd/100-2bb)/sd];
    rej=1-2n q[-clip]-q[-(988r/1000-197sd/100-2bb)/sd];
    {n,r,prec,pow,rej,(197sd/100+bb)/r},
    {s,{{854,8151/1000,10703/10000},{776,7512/1000,10716/10000}}}];
  {geom,FullSimplify[lim],f,
   N[{imp,k2,Dc[249,99/1000],Dc[287,1/10],C0[-89/100]+7/10^4},13],N[store,18]}
]
