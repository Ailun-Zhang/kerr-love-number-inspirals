Block[{p=-1/2,k=3/16,phase,h,mu,a,f,z,x,y,d,phi,R,ratio},
phase=Exp[-I (8/5+2 Log[3/5])];
h=Product[(p+I j k)/(p-I j k),{j,1,2}];
mu[t_,r_,s_]:=r Exp[I p(t-1/2)]+s Exp[I p(t+1/2)];
z=N[phase h {mu[182,4385/100000,-5615/100000],mu[499/2,-4546/100000,5139/100000]},60];
ratio[u_]:=(1-Abs[u]^2)/Abs[1+u]^2;
phi=NormalDistribution[];
R=N[Map[CDF[phi,InverseCDF[phi,1/20]+#+187/1000+18/100]&,{78415/100000,731/1000}],20];
{N[z,20],N[ratio /@ z,20],R,FullSimplify[(x-y^2/x)/(2 (x-y)),Assumptions->{x>y>=0}]}]
