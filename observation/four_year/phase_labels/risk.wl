Module[{nuA,nuK,d0,p0,ratio0,j0,b0,M0,power0,check0},
 d0[z0_]:=Sqrt[1-z0^2];
 p0[z0_]:=-z0/(1+d0[z0]);
 ratio0[z0_]:=-j0 d0[z0]/(2 z0);
 check0=FullSimplify[{
    D[p0[b0],b0]+1/(d0[b0](1+d0[b0])),
    D[2 ArcTan[ratio0[b0]],b0]-j0/(d0[b0] b0^2(1+ratio0[b0]^2))},
    Assumptions->0<b0<1&&1<=j0<=2];
 M0=1103*93*12;
 nuK=(105/100)(Sqrt[((53564/1000) (1335/100)/1102)^2+((59314/1000)/92)^2+
       ((7126/1000)/11)^2+(852/1000)^2]+1/100000+31/1000)+1/10000;
 nuA=(95/100)(15348-187-180-31-1-852)/1000;
 power0[th_,add_]:=N[N[{M0 CDF[NoncentralChiSquareDistribution[16,(1338/100-add)^2],th^2],
     1-350000 SurvivalFunction[NoncentralChiSquareDistribution[16,(152/100+add)^2],th^2]},100],24];
 {check0,M0,N[{nuK,nuA},20],power0[870/100,0],power0[861/100,1/10]}]
