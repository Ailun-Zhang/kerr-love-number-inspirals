(* Neutral Kerr exterior. M=1. 0<y=chi^2<1. Signed tests. Low 21 is a current. *)
Module[{wd,row,poly,rq,y,weight,legs,slots,by,tag,mat,block,sum,absorb,phase,x,minor,
   target,detphase,sg,sig,qr,qt,diff,a0,a1,f0,f1,h,j,r,coeff,mon,det0,km,rm,ans,den,n,
   re,im,q,z,X,b,w,Y,ind,raw,rec,p2,select,u,m,sh,shift,sa,sb,drop,p,wat,aa,ee,zz,qu,mu,
   kap,angular,test3,mix,ar,jn,ja,fnull,signed,realonly,rate,cmp,j0,j1},
wd=FileNameJoin[{DirectoryName[$InputFileName],"radial"}];
rq[v_]:=With[{t=StringSplit[StringReplace[v,"-"->""],"/"]},If[StringStartsQ[v,"-"],-1,1] FromDigits[t[[1]]]/If[Length[t]==2,FromDigits[t[[2]]],1]];
poly[v_List]:=Total[MapIndexed[rq[#1]y^(First[#2]-1)&,v]];
slots={21,31,33,55,22};
weight=<|1->16/75,2->8/3,3->16/5,5->256/63|>;
legs=<|"O"->{1,1,1,-3},"H"->{-1,-1,-3,5},"J"->{3,3,-1,-5},"R"->{1,2,2,-5},"B"->{-1,2,2,-3}|>;
by[t_,l_]:=by[t,l]=Import[FileNameJoin[{wd,t<>ToString[l]<>If[MemberQ[{"H","J","R"},t],"15","13"]<>".json"}],"RawJSON"];
row[t_,v_]:=Module[{q=Abs[v],d=by[t,Abs[v]]},-2 v weight[q]d["multiplicity"] Table[If[Mod[mode,10]==q,poly[Lookup[d["components"],ToString[Quotient[mode,10]],{"0"}]],0],{mode,slots}]];
block[t_]:=block[t]=Map[row[t,#]&,legs[t]];
sum[t_]:=Total[block[t]];tag=Keys[legs];
absorb=Map[sum,tag];
phase=Table[Sign[legs[t]].block[t],{t,tag}];
minor=Factor[Det[{block["O"][[1,1;;2]],block["R"][[1,1;;2]]}]];
target=Factor[minor+4294967296*y*(3*y-4)^2*(8*y-9)*(555698880*y^4+842452992*y^3+362391699*y^2+35998400*y+594720)/14256653617065234375];
sg[v_]:=Module[{a=Factor[Cancel[v]]},{CountRoots[Numerator[a],{y,0,1}]-Exponent[Numerator[a],y,Min],CountRoots[Denominator[a],{y,0,1}],Sign[a/.y->1/2]}];
det0=Factor[Det[absorb[[1;;4,{1,2,4,5}]]]];
detphase=Factor[Det[phase]];
(* O,R slot inversion. X is twice the paired K_i A coefficient divided by i chi. *)
X=Array[x,4];raw=(X-Total[X])/2;
rec=Simplify[2(raw-Total[raw]/3)-X];
q=Array[re,3]+I Array[im,3];Y=q[[{1,2,2,3}]];
ind=Simplify[ComplexExpand[(Conjugate[Y]-Total[Y]+Y)/2]];
rm=ComplexExpand[Re[Total[ind[[{1,4}]]]]+2re[2]];
signed=(Y-Total[Y])/2;
realonly=Expand[2(signed[[2]]-signed[[1]]-signed[[4]])/3-q[[2]]];
(* Single differential test with the first paper's transverse quadrupole. *)
test3[t_]:=poly[by[t,3]["alpha"]];
sa=Simplify[-9/32 test3["A"]-2(42+264y)/495];
sb=Simplify[9/64 test3["B"]-2(14-443y)/495];
rate=Factor[8*2*3*weight[3]*2/35];
(* Reversals for analyzer 55. Signed quartets. *)
coeff[t_]:=Factor[-legs[t].Map[Total,block[t]]];
h=2coeff["H"];j=coeff["J"];r=Factor[Cancel[j/h]];
jn=Numerator[Together[r-3]];ja=Numerator[Together[r-3/2]];
j0=Sort[N[Sqrt[Select[NSolveValues[jn==0,y,Reals,WorkingPrecision->50],0<#<1&]],17]];
If[CountRoots[jn,{y,0,1}]!=Length[j0],Return[$Failed]];
j1=Sort[N[Sqrt[Select[NSolveValues[ja==0,y,Reals,WorkingPrecision->50],0<#<1&]],17]];
If[CountRoots[ja,{y,0,1}]!=Length[j1],Return[$Failed]];
{Map[Factor,Map[Total,absorb]],target,sg[minor],sg[det0],sg[detphase],
 Map[sg,{sum["O"][[3]],sum["R"][[4]],sum["R"][[5]]}],
 rec,rm,realonly,sa,sb,rate,sg[D[r,y]],N[{r/.y->0,r/.y->1},12],j0,j1}]