#include "mex.h"
#include "math.h"
#include "complex.h"
#include <stdlib.h>
#include <time.h>
#include <stdio.h>

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    const double pi = 3.1415926536;

    /* Set input which is r0 and p0 */
    double *p0;
    double *freq;
    double r0, omega;
    double mu_0;
    int Nfreq;
    int m;
    r0 = mxGetScalar(prhs[0]);
    p0 = mxGetPr(prhs[1]);
    //omega = mxGetScalar(prhs[2]);
    freq = mxGetPr(prhs[2]);
    Nfreq = mxGetN(prhs[2]);
    m = mxGetM(prhs[2]);
    mu_0 = mxGetScalar(prhs[3]);
    double *params = mxGetPr(prhs[4]);


    if (Nfreq==1 && m!=1) {
        Nfreq = m;
        m = 1;
    }


    double VL = params[0];
    double DeltaT = params[1];
    double VT = params[2];
    //double mu_0 = -0.0;
    double tau = params[3];
    double Vth = params[4];
    double Vre = params[5];
    double tref = params[6];
    double sigma = params[7];
    double sigma2 = sigma*sigma;
    double c = params[8];     //fraction of common input
    //double tau_syn = 5.0;
    //double w1_syn = 0.8;
    //double w2_syn = 0.8;

    /* discretize V */
    double dV = params[9];
    double Vlb = params[10];
    double V = Vth;

    int nV = (int) floor( (Vth-Vlb)/dV );
    int kre = (int) round( (Vre-Vlb)/dV );
    int k = 0;
    double sigma2_1 = 1;
    double F_E;
    double F_sigma[nV];

    double complex jr[nV];
    double complex je[nV];
    double complex pr[nV];
    double complex pe[nV];

    double P0[nV];

    double I0[nV];
    double G[nV];
    double alpha[nV];
    double beta[nV];



    //prhs[0] = mxCreateDoubleMatrix(1,1,mxREAL);
    //prhs[1] = mxCreateDoubleMatrix(1,nV,mxREAL);



    //printf("Nfreq : %d\n", Nfreq);
    ////////////////////////////////////


    /* set initial value for I0, alpha, beta, since they only relate to V */
    /*
    for(k=0;k<nV;k++){
        jr[k] = 0.0 + 0.0 * I;
        je[k] = 0.0 + 0.0 * I;
        pr[k] = 0.0 + 0.0 * I;
        pe[k] = 0.0 + 0.0 * I;

        V = Vlb + (k-1)*dV;
        I0[k] = gL*(V-VL) - gL*DT*exp((V-VT)/DT) - mu_0;
        G[k] = I0[k]/(gL*sigma2);
        alpha[k] = exp(dV*G[k]);
        if(fabs(G[k])<0.000000001) {alpha[k] = 1; beta[k] = 1;}
        else { beta[k] = (alpha[k]-1)/G[k] ; } 
        P0[k] = r0 * p0[k]; 
        if( (k>=kre)&&(k<=nV) ) { P0[k] +=  r0*tref/(Vth-Vre) ;  }         

    }
    */


    for(k=0;k<nV;k++){

        jr[k] = 0.0 + 0.0 * I;
        je[k] = 0.0 + 0.0 * I;
        pr[k] = 0.0 + 0.0 * I;
        pe[k] = 0.0 + 0.0 * I;

        V = Vlb + (k-1)*dV;
        I0[k] = (V-VL) - DeltaT*exp((V-VT)/DeltaT) - mu_0;
        G[k] = I0[k]/(sigma2);
        alpha[k] = exp(dV*G[k]);
        if(fabs(G[k])<0.000000001) {alpha[k] = 1; beta[k] = 1/sigma2  ;}
        else { beta[k] = (alpha[k]-1) / ( G[k] * sigma2 ) ; }
        P0[k] = r0 * p0[k]; 
        if( (k>=kre)&&(k<=nV) ) { P0[k] +=  r0*tref/(Vth-Vre) ;  }            

    }

    /* set the boundary value */
    jr[nV-1] = 1.0 + 0.0 * I;
    je[nV-1] = 0.0 + 0.0 * I;
    pr[nV-1] = 0.0 + 0.0 * I;
    pe[nV-1] = 0.0 + 0.0 * I;

    /* Set the Output */
    double *rer, *rei;    //Re(re) and Im(re)
    //double *Testr, *Testi;
    double *Fs;

    //double *Pe;
    plhs[0] = mxCreateDoubleMatrix(1,Nfreq,mxCOMPLEX);
    plhs[1] = mxCreateDoubleMatrix(1,nV,mxREAL);


    rer = mxGetPr(plhs[0]);
    rei = mxGetPi(plhs[0]);

    Fs = mxGetPr(plhs[1]);

    for(k=0;k<nV;k++){
        Fs[k] = 0.0;
    }

    //Testr = mxGetPr(plhs[1]);
    //Testi = mxGetPi(plhs[1]);
    //Pe = mxGetPr(plhs[1]);
    //////////////////////////////////

    int f = 0;
    //double omega;

    //double complex Qe[nV];
    //double complex Qsp[nV];

    for(f=0; f<Nfreq; f++){

        //omega = 2*pi*freq[f];

        omega = freq[f] * 2 * pi;


        for(k=nV-2;k>=0;k--){

            jr[k] = jr[k+1] + dV*I* omega *pr[k+1];  if(k==kre) { jr[k] -= cexp(-I*omega*tref); }
            pr[k] = pr[k+1] * alpha[k+1] + tau * jr[k+1] * beta[k+1];

            je[k] = je[k+1] + dV*I* omega *pe[k+1];  //if(k==kre) { j0[k] -= cexp(-I*omega*tref); }
            V = Vlb + (k)*dV;
            /*
            if(k!=0){
                //F_sigma = - (V - VL + DeltaT * exp((V - VT)/DeltaT) ) / tau * P0[k] + j0[k];
                F_sigma[k] = sigma2_1 / tau * (P0[k+1]-P0[k])/dV;
            }
            else{
                F_sigma[k] = sigma2_1 / tau * (P0[k+1]-P0[k])/dV;
            }
            */
            F_sigma[k] = sigma2_1 / tau * (P0[k+1]-P0[k])/dV;
            //F_sigma = - sigma2_1 * r0 / ( DeltaT * DeltaT * exp((V - VT)/DeltaT) );
            //pe[k] = pe[k+1] * alpha[k+1] + tau * ( je[k+1] - r0*p0[k+1]/tau ) * beta[k+1];
            pe[k] = pe[k+1] * alpha[k+1] + tau * ( je[k+1] + F_sigma[k] ) * beta[k+1];

            //Testr[k] = creal(P0[k]);
            //Testi[k] = cimag(beta[k]); 
            Fs[k] = F_sigma[k];

        } //end loop for voltage V
        
        //deal with the refactory period
        rer[f] = creal(-je[0]/jr[0]);
        rei[f] = cimag(-je[0]/jr[0]);

        /*
        for(k=0;k<nV;k++){
            Qe[k] = pe[k] + re[f]*pr[k];
            if( (k>=kre)&&(k<=nV) ){
                Qsp[k] = cexp(- I*omega*tref*(V-Vth)/(Vth-Vre)) ;
            }
            else { Qsp[k] = 0;}
            Pe[k] = Qe[k] + tref*te*Qsp[k]

        }
        */

    } // end loop for frequency omega


}










