ClearAll[Phi, inv, strip, success, report];
Phi[x_] := Erfc[-x/Sqrt[2]]/2;
inv[x_] := InverseCDF[NormalDistribution[],x];
strip[s_,e_,err_] := Module[{a,v,x},a=Phi[inv[1/20]+err];
 v=x/.FindRoot[Phi[x-s]-Phi[-x-s]==a,{x,1/2},WorkingPrecision->60];
 Phi[inv[2Phi[v]-1]+e]];
success[d_,B_,sd_,n_,h_:555/100]:=N[{1-2 n Phi[-h]-2Phi[-197/100],
 1-2 n Phi[-h]-2Phi[-(89/100 d-2B-197/100 sd)/sd]},24];
report={success[74547/10000,10503/10000,1075/1000,3534],
 success[89693/10000,1061/1000,1071/1000,3598],
 success[75958/10000,12027/10000,10732/10000,2466],
 N[{strip[1999/1000,88/1000,30/1000],
 strip[1993/1000,91/1000,31/1000],strip[2552/1000,117/1000,179/1000],
 Phi[inv[1/20]+832/1000],Phi[inv[1/20]+95/100 832/1000]},19],
 {1932/1000+30/1000<999/1000+968/1000,968/1000+30/1000<1}};
report