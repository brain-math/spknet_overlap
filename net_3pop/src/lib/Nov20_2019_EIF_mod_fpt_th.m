function [r0, p0, AE, Asigma, fr, fi, C2] = Nov20_2019_EIF_mod_fpt_th(freq,mu_in_eff,params)


[r0,p0] = Jun21_2019_EIF_steady(mu_in_eff,params);

A1 = Jun24_2019_EIF_resp(r0,p0,freq,mu_in_eff,params);
[A2,~] = Nov18_2019_EIF_SigmaMod(r0,p0,freq,mu_in_eff,params);

AE = A1;
Asigma = A2;

%params = [E0,DeltaT,VT,tau0,Vth,Vre,ref,sigma,c,dV,Vlb];
% lfth=0.1/1000; hfth=1000/1000; nfth=1000;
% freq=(exp(linspace(log(lfth),log(hfth),nfth))');


[fr,fi] = Jun25_2019_EIF_fpt(freq,mu_in_eff,params);

f = fr + fi*1i;

rho = f./(1-f);

C2 = (1 + 2*real(rho)).'*r0;



end