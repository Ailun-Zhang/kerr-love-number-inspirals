(* Real positive endpoints, t in [0,1], eta in (0,1/4], xe=3/20. Standard Gaussian errors. *)
Module[{x,t,g,elow,ehigh,ps,qs,xe=3/20,rs,a,b,upper,ineq,nd,mu,s0,kerr,epsilon,w,y,id,mp,ls,lo,hi},
g[x_]:=1-5x+5x^2;
elow=(5-Sqrt[10])/15; ehigh=(15-Sqrt[65])/40;
ps=elow g[elow];qs=ehigh^2 g[ehigh];
rs=(288/5) xe^(5/2) qs/ps;
a=t^12+2370649447/10^10-10035179661/10^10 t^3;
b=t^17-3546669551/10^10;
upper=238571299/10^9;
ineq=upper^2-a^2-(75471/10^6)^2 b^2;
nd=NormalDistribution[0,1];mu=InverseCDF[nd,19/20];
s0=2mu/((5*650/4096)xe^6 ps upper);
epsilon=(Cos[11w/30]-Cos[w/2])/(1+Cos[11w/30]);
mp=1/10;
y=Exp[-2 I(8/5+2 Log[3/5])/2] Product[(-1/2+I j*3/16)/(-1/2-I j*3/16),{j,1,2}] *
   (4385 Exp[-I*363/4]-5615 Exp[-I*365/4])/10^5;
kerr=(1-Abs[y]^2)/Abs[1+y]^2;
{FullSimplify[MaxValue[{x g[x],0<=x<=1/4},x]==ps&&MaxValue[{x^2 g[x],0<=x<=1/4},x]==qs],
 N[{rs,s0},18],{CountRoots[ineq,{t,0,1}],(ineq/.t->0)>0,(ineq/.t->1)>0},
 Table[N[w/.FindRoot[epsilon==k,{w,3},WorkingPrecision->40],16],{k,{10/41,10/39}}],
 N[{kerr,CDF[nd,1152/1000-mu],CDF[nd,1099/1000-mu]},18]}
]
