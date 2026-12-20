Module[{c,p,k,G,f,z,curve,nd,probe},
 p=-1/2; k=3/16; G=Exp[-I (8/5+2 Log[3/5])]Product[(p+I j k)/(p-I j k),{j,1,2}];
 c=21125079/100000;
 f=G Exp[I p c] ( {-5130507,4387664} . Exp[I p {-1/2,1/2}])/10^8;
 nd=NormalDistribution[];
 probe[s_,e_,d_]:=Module[{alpha,u,t},
  alpha=N[CDF[nd,InverseCDF[nd,1/20]+d],50];
  u=t/.FindRoot[CDF[nd,t-s]-CDF[nd,-t-s]==alpha,{t,1/5},WorkingPrecision->42];
  N[CDF[nd,InverseCDF[nd,2 CDF[nd,u]-1]+e],22]];
 {N[(1-Abs[f]^2)/Abs[1+f]^2,22],
 probe[13306319898828607/10^16,359422095488936/10^16,8371876215856743/10^17],
 probe[13306319898828607/10^16,359422095488936/10^16,5872886897970075/10^16],
 probe[15159962047230084/10^16,4192411496356079/10^17,2135256935492717/10^17],
 probe[15159962047230084/10^16,4192411496356079/10^17,14626130876301394/10^17]}]
