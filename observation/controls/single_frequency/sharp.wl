(* Fourier convention exp(i p t); 0<b<a, 0<b w<=Pi/2, a w<=Pi.  *)
Module[{a,b,w,t,pr,qr,c,h,ag,bg,e,u,v,p,d,z,eq,rx,j,q,s,r,x,y,tm,kt,cut,F,gain,tar},
 e=(c-h)/(1+c);ag=(1+h)/(1+c);bg=v/u; pr=(ag+bg)/2; qr=(ag-bg)/2;
 eq=Together/@{1-pr-qr-e,h-(pr+qr)c+e,v-(pr-qr)u,(c-1/2 (c-I u+c+I u))/(1+c),(c-(h-I v+h+I v)/2)/(1+c)-e};
 AppendTo[eq,FullSimplify[TrigExpand[ (Cos[x]-(p+q)Cos[y])^2+(Sin[x]-(p-q)Sin[y])^2-(1-p-q)^2-4 (p Sin[(x-y)/2]^2+q Sin[(x+y)/2]^2-p q Sin[y]^2) ]]];
 AppendTo[eq,FullSimplify[D[Sin[x r]/Sin[y r],r]-Sin[x r]/Sin[y r](x Cot[x r]-y Cot[y r])]];
 AppendTo[eq,FullSimplify[ D[x Cot[x],x]-(Sin[2x]-2x)/(2 Sin[x]^2)]];
 AppendTo[eq,FullSimplify[ D[(Cos[b w]-Cos[a w])/(1+Cos[b w]),w]- (1+Cos[a w])/(1+Cos[b w]) (a Tan[a w/2]-b Tan[b w/2]),Assumptions->{0<b<a,0<a w<Pi}]];
 AppendTo[eq,FullSimplify[(1-r^2)/(1-r)^2-(1+r)/(1-r)]];
 AppendTo[eq,FullSimplify[(1-r^2)/(1+r)^2-(1-r)/(1+r)]];
 cut[a_,b_,k_]:=w/.FindRoot[(Cos[b w]-Cos[a w])/(1+Cos[b w])==k,{w,3},WorkingPrecision->65,PrecisionGoal->46];
 z=Table[With[{af=1/2,bf=bx}, {bf,cut[af,bf,10/41],cut[af,bf,10/39],N[Pi/(2bf),35]}],{bx,{1/3,9/25,11/30,3/8}}];
 If[!And@@(TrueQ[#==0]&/@eq),Return[eq]];
 {Length[eq],Total[Abs[eq]],N[z,16],N[(Cos[3*11/30]-Cos[3/2])/(1+Cos[3*11/30]),15]}]
