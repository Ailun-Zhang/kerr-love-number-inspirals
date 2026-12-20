Module[{err,kerr,phys,bound,hyp,mom,phi,var,u1,u2,comp,theta},
err[threshold_,shift_]:=9225 CDF[NoncentralChiSquareDistribution[16,shift^2],threshold^2];
kerr[threshold_,shift_]:=1-100000 SurvivalFunction[NoncentralChiSquareDistribution[16,shift^2],threshold^2];
var=Sqrt[(50261/1000 (1335/100)/1024)^2+(5166/1000/8)^2];
phys={(21/20)(var+31/1000)+1/10000,(19/20)(12848/1000-187/1000-31/1000-18/100-1/1000)};
hyp={{818/100,1182/100,1},{808/100,1172/100,11/10},{805/100,1168/100,114/100}};
bound=Table[N[N[{err[t[[1]],t[[2]]],kerr[t[[1]],t[[3]]]},80],25],{t,hyp}];
comp=FullSimplify[(Cos[theta]-Cos[phi])(Cos[theta]+Cos[phi])-(Sin[phi]-Sin[theta])(Sin[phi]+Sin[theta]),Assumptions->0<=theta<=phi<Pi/2];
mom=FullSimplify[{(1-2Cos[phi]/(1+Cos[phi]))-(1-Cos[phi])/(1+Cos[phi]),(1-2/(1+Cos[phi]))+(1-Cos[phi])/(1+Cos[phi])},Assumptions->0<=phi<Pi/2];
{comp,mom,N[var,18],N[phys,18],bound}]
