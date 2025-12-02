#include "mex.h"
#include "math.h"
#include "complex.h"
#include <stdlib.h>
#include <stdio.h>

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
	const double pi = 3.1415926536;

    double mu_0 = mxGetScalar(prhs[0]);
    double *params = mxGetPr(prhs[1]);


    
    double VL = params[0];
    double DeltaT = params[1];
    double VT = params[2];
    double tau = params[3];
    double Vth = params[4];
    double Vre = params[5];
    double tref = params[6];
    double sigma = params[7];
    double sigma2 = sigma*sigma;
    double c = params[8];  

    double dV = params[9];
    double Vlb = params[10];



    /* discretize V */
    //double dV = 1.0/100;
    //double Vlb = -100.0;
    double V = Vth;

    int nV = (int) floor( (Vth-Vlb)/dV );
    int kre = (int) round( (Vre-Vlb)/dV );
    int k = 0;


    double j0[nV];
    double *p0;
    plhs[1] = mxCreateDoubleMatrix(1,nV,mxREAL);
    p0 = mxGetPr(plhs[1]);


    double I0[nV];
    double G[nV];
    double alpha[nV];
    double beta[nV];

	/* set initial value for I0, alpha, beta, since they only relate to V */
    for(k=0;k<nV;k++){

		j0[k] = 0.0;
		p0[k] = 0.0;

		V = Vlb + (k-1)*dV;
		I0[k] = (V-VL) - DeltaT*exp((V-VT)/DeltaT) - mu_0;
		G[k] = I0[k]/(sigma2);
		alpha[k] = exp(dV*G[k]);
		if(fabs(G[k])<0.000000001) {alpha[k] = 1; beta[k] = 1/sigma2  ;}
		else { beta[k] = (alpha[k]-1) / ( G[k] * sigma2 ) ; }          

    }

	/* set the boundary value */
    j0[nV-1] = 1.0 ;
    p0[nV-1] = 0.0 ;

    /* Set the Input and Output */
    double *r0;
	plhs[0] = mxCreateDoubleMatrix(1,1,mxREAL);
	r0 = mxGetPr(plhs[0]);



	for(k=nV-2;k>=0;k--){

		j0[k] = j0[k+1] ;  if(k==kre) { j0[k] -= 1; }
		p0[k] = p0[k+1] * alpha[k+1] + tau * j0[k+1] * beta[k+1]; 

	} //end loop for voltage V
 		
	double p0_sum=0;
    for(k=0;k<nV;k++){
        p0_sum += p0[k];
    }
    r0[0] = 1/( dV * p0_sum + tref);


}










