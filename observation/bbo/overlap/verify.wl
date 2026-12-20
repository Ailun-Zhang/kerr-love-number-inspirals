Module[{ap,aq,aa,ab,ac,ad,gram,U,V,probe,reg,gw,err},
gram=TrigReduce/@Flatten[2Outer[Times,{Cos[ap],Sin[ap]},{Cos[aq],Sin[aq]}]-
  {{Cos[ap-aq]+Cos[ap+aq],Sin[ap+aq]-Sin[ap-aq]},
   {Sin[ap+aq]+Sin[ap-aq],Cos[ap-aq]-Cos[ap+aq]}}];
U=(aa+ad)^2+(ac-ab)^2;V=(aa-ad)^2+(ac+ab)^2;
probe={Expand[(U+V)/2-(aa^2+ab^2+ac^2+ad^2)],
  Expand[(U-V)^2/16-(aa*ad-ab*ac)^2]};
reg[aq_]:=3 aq^2-2 aq^3;
gw=Integrate[{reg[ap],reg[ap]^2},{ap,0,1}];
err=N[4*((1/4)^9/9!+Exp[1/4]*28^113/113!),22];
{gram,probe,gw,err,N[4*(7/2)^27/27!,20]}]
