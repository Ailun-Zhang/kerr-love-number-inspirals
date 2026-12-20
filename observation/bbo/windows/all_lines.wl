(* Real independent unit Gaussian quadratures, 95% coverage, gains 1 or 19/20. The distances are rounded outwards before the probability calculation. *)
Module[{g,gi,p,strip,check},
 g[z_]:=Erfc[-N[z,65]/Sqrt[2]]/2;gi[z_]:=-Sqrt[2]InverseErfc[2N[z,65]];p=gi[1/20];
 strip[s_,e_,b_]:=Module[{l=0,r=12,v,al=g[p+b]},Do[v=(l+r)/2;If[g[v-s]-g[-v-s]>=al,r=v,l=v],{160}];g[gi[2g[r]-1]+e]];
 check[{s_,e_,d_,b_},h_]:={strip[h s,h e,h b],g[p+h(d-1819/1000+b)]};
 N[Table[check[z,h],{z,{{2552,117,2472,179},{2081,96,2016,174}}/1000},{h,{1,19/20}}],22]]
