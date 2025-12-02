#include "mex.h"
#include "math.h"
#include "complex.h"
#include <stdlib.h>
#include <time.h>
#include <stdio.h>

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
	const double pi = 3.1415926536;

    /* Set the Input and Output */
    double *freq, *f0r, *f0i;
    int Nfreq, m;

    freq = mxGetPr(prhs[0]);
    Nfreq = mxGetN(prhs[0]);
    m = mxGetM(prhs[0]);     // Should it be prhs[0]?????    
    double mu_0 = mxGetScalar(prhs[1]);
    double *params = mxGetPr(prhs[2]);

    if (Nfreq==1 && m!=1) {
        Nfreq = m;
        m = 1;
    }

    //printf("Nfreq : %d\n", Nfreq);


    double VL = params[0];
    double DeltaT = params[1];
    double VT = params[2];

    double tau = params[3];
    double Vth = params[4];
    double Vre = params[5];
    double ref = params[6];
    double sigma = params[7];
    double sigma2 = sigma*sigma;
    double c = params[8];
    double dV = params[9];
    double Vlb = params[10];
    double V = Vth;

    int nV = (int) floor( (Vth-Vlb)/dV );
    int kre = (int) round( (Vre-Vlb)/dV );
    int k = 0;


    double complex jf[nV];
    double complex j0[nV];
    double complex pf[nV];
    double complex p0[nV];

    double I0[nV];
    double G[nV];
    double alpha[nV];
    double beta[nV];




	/* set initial value for I0, alpha, beta, since they only relate to V */
    for(k=0;k<nV;k++){
    	jf[k] = 0.0 + 0.0 * I;
		j0[k] = 0.0 + 0.0 * I;
		pf[k] = 0.0 + 0.0 * I;
		p0[k] = 0.0 + 0.0 * I;

        V = Vlb + (k-1)*dV;
        I0[k] = (V-VL) - DeltaT*exp((V-VT)/DeltaT) - mu_0;
        G[k] = I0[k]/(sigma2);
        alpha[k] = exp(dV*G[k]);
        if(fabs(G[k])<0.000000001) {alpha[k] = 1; beta[k] = 1/sigma2  ;}
        else { beta[k] = (alpha[k]-1) / ( G[k] * sigma2 ) ; }           

    }

	/* set the boundary value */
    jf[nV-1] = 1.0 + 0.0 * I;
    j0[nV-1] = 0.0 + 0.0 * I;
    pf[nV-1] = 0.0 + 0.0 * I;
    p0[nV-1] = 0.0 + 0.0 * I; 



	plhs[0] = mxCreateDoubleMatrix(Nfreq,1,mxREAL);
	plhs[1] = mxCreateDoubleMatrix(Nfreq,1,mxREAL);

	f0r = mxGetPr(plhs[0]);
	f0i = mxGetPr(plhs[1]);

 	int f = 0;
 	double omega;

    for(f=0; f<Nfreq; f++){

    	omega = 2*pi*freq[f];


    	for(k=nV-2;k>=0;k--){

    		jf[k] = jf[k+1] + dV*I* omega *pf[k+1]; //if(k==kre) { jf[k] -= cexp(-I*omega*ref); }
    		pf[k] = pf[k+1] * alpha[k+1] + tau * jf[k+1] * beta[k+1];

    		j0[k] = j0[k+1] + dV*I* omega *p0[k+1];  if(k==kre) { j0[k] -= cexp(-I*omega*ref); }
    		p0[k] = p0[k+1] * alpha[k+1] + tau * j0[k+1] * beta[k+1]; 

    	} //end loop for voltage V
 		
	f0r[f] = creal(-j0[0]/jf[0]);
	f0i[f] = cimag(-j0[0]/jf[0]);


    } // end loop for frequency omega





}