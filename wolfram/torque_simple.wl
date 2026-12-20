Module[{t,e,p,q,g,r,w,h=2387/10000,c=5*650/4096(3/20)^6},
 g=1-5e+5e^2;
 p=MaxValue[{e*g,0<=e<=1/4},e];q=MaxValue[{e^2*g,0<=e<=1/4},e];
 r=288/5*(3/20)^(5/2)*q/p;
 w=h^2-(t^12+237/1000-2007/2000 t^3)^2-(755/10000)^2(t^17-355/1000)^2;
 {FullSimplify[r<755/10000],CountRoots[w,{t,0,1}],w/.t->0,w/.t->1,N[Maximize[{-w,0<=t<=1},t],12],
  N[2 InverseCDF[NormalDistribution[],95/100]/(c*p*h),14]}]