#include <math.h>
#include <stdlib.h>
#include <time.h>
#include <stdio.h>
#include "mex.h"


/* Constants for ran2 random number generator. From Numerical Recipes. */
#define IM1 2147483563
#define IM2 2147483399
#define AM (1.0/IM1)
#define IMM1 (IM1-1)
#define IA1 40014
#define IA2 40692
#define IQ1 53668
#define IQ2 52774
#define IR1 12211
#define IR2 3791
#define NTAB 32
#define NDIV (1+IMM1/NTAB)
#define EPS 1.2e-7
#define RNMX (1.0-EPS)


#define spkAmount 80000000 // Maximum number of spikes to record
/* declare functions used other than mexFunction*/
double ran2(long *idum);    /* Ran2 uniform random deviate generator from Numerical Recipes */
double gasdev(long *idum);

void mexFunction(int nlhs, mxArray *plhs[],
        int nrhs, const mxArray *prhs[])
{
    /* define the parameters */
    int n;
    int k;
    int n1;         // index for neurons
    int n2;
    int t;          // time step (integer)
    int spkCtr = 0;

    double *seed, *Conn_input, *params_Conn_in;
    seed = mxGetPr(prhs[0]);
    Conn_input = mxGetPr(prhs[1]); // This is Conn_C(pre,post) after transpose in MATLAB
    params_Conn_in = mxGetPr(prhs[2]);
    double *params_time = mxGetPr(prhs[3]);
    double *params_net = mxGetPr(prhs[4]);

    // Set the params_Conn=(NA, NB, NO, NU, NI);
    int NA = round(params_Conn_in[0]); 
    int NB = round(params_Conn_in[1]); 
    int NO = round(params_Conn_in[2]); 
    int NU = round(params_Conn_in[3]); 
    int NI = round(params_Conn_in[4]); 

    int NE_total = NA + NB + NO + NU;     
    int N_total_neurons = NE_total + NI;  

    mexPrintf("New Network Structure (Simplified Names):\n");
    mexPrintf("NA: %d, NB: %d, NO: %d, NU: %d\n", NA, NB, NO, NU);
    mexPrintf("Total Excitatory (NE_total): %d, Total Inhibitory (NI): %d\n", NE_total, NI);
    mexPrintf("Grand Total Neurons (N_total_neurons): %d\n", N_total_neurons);

    const int popA_start = 0;
    const int popO_start = NA;
    const int popB_start = NA + NO;
    const int popU_start = NA + NO + NB;
    const int popI_start = NE_total;

    const int popA_end = NA;
    const int popO_end = NA + NO;
    const int popB_end = NA + NO + NB;
    const int popU_end = NE_total; 
    const int popI_end = N_total_neurons; 

    double time_length = params_time[0];
    double time_train = params_time[1];
    double dt = params_time[2];

    double tau0 = params_net[1];
    double Vth = params_net[2];
    double Vre = params_net[3];
    double E0 = params_net[4];
    double DeltaT = params_net[5];
    double VT = params_net[6];
    double ref = params_net[7];
    double tau_syn = params_net[8];
    double mu_in = params_net[9];
    double sigma = params_net[10];
    double sigma1 = params_net[11];
    double sigma2 = params_net[12];
    
    double Fpot = params_net[13];
    double Fdep = params_net[14];
    double tau_pot = params_net[15];
    double tau_dep = params_net[16];
    double tau_dep_shift = params_net[17];
    double wmaxEE = params_net[18];
    double tau_I = params_net[19];
    double FI = params_net[20];
    double rE_bar = params_net[21];
    double wmaxEI = params_net[22];

    mexPrintf("wmaxEI is : %f!\n",wmaxEI);
    
    double *Conn, *Conn0; // These will be Conn(pre,post)
    Conn = mxMalloc(N_total_neurons*N_total_neurons*sizeof(double));
    Conn0 = mxMalloc(N_total_neurons*N_total_neurons*sizeof(double));

    for(n=0;n<N_total_neurons;n++){
        for(k=0;k<N_total_neurons;k++){
            Conn[n*N_total_neurons+k] = Conn_input[n*N_total_neurons+k];
            Conn0[n*N_total_neurons+k] = Conn_input[n*N_total_neurons+k];
        }
    }

    long idum;
    idum = seed[0]<0?(long)seed[0]:-(long)seed[0];
    
    printf("Start setting parameters\n");

    double xi;
    double x1;
    double x2;

    double *V, *V0, *tlast, *Isyn, *spk_num;    
    V = mxMalloc(N_total_neurons*sizeof(double));
    V0 = mxMalloc(N_total_neurons*sizeof(double));
    tlast = mxMalloc(N_total_neurons*sizeof(double));
    Isyn = mxMalloc(N_total_neurons*sizeof(double));
    spk_num = mxMalloc(N_total_neurons*sizeof(double));

    double *syn_pre, *syn_pre0, *syn_post, *syn_post0;
    double *syn_pre_exp, *syn_post_exp;
    double *synI_pre, *synI_pre0, *synI_post, *synI_post0;

    syn_pre = mxMalloc(N_total_neurons*sizeof(double));
    syn_pre0 = mxMalloc(N_total_neurons*sizeof(double)); 
    syn_post = mxMalloc(N_total_neurons*sizeof(double));
    syn_post0 = mxMalloc(N_total_neurons*sizeof(double)); 
    syn_pre_exp = mxMalloc(N_total_neurons*sizeof(double));
    syn_post_exp = mxMalloc(N_total_neurons*sizeof(double));

    synI_pre = mxMalloc(N_total_neurons*sizeof(double));
    synI_pre0 = mxMalloc(N_total_neurons*sizeof(double)); 
    synI_post = mxMalloc(N_total_neurons*sizeof(double));
    synI_post0 = mxMalloc(N_total_neurons*sizeof(double));
    
    for(n=0;n<N_total_neurons;n++)
    {
        tlast[n] = -ref -1.0; 
        spk_num[n] = 0;
        V0[n] = Vre; 
        V[n] = Vre;
        Isyn[n] = 0.0;

        syn_pre[n] = 0.0; syn_pre0[n] = 0.0;
        syn_post[n] = 0.0; syn_post0[n] = 0.0;
        syn_pre_exp[n] = 0.0; syn_post_exp[n] = 0.0;

        synI_pre[n] = 0.0; synI_pre0[n] = 0.0;
        synI_post[n] = 0.0; synI_post0[n] = 0.0;
    }

    int Tloop = (int)(time_length/dt);
    int Ttrain = (int)(time_train/dt);
    int kref_steps = (int)(ref/dt); 

    int dt_w = 400; 
    double w_temp = 0;
    int count_W = 0;
    int Tloop_W = (int)(Tloop/dt_w)+1;

    mexPrintf("kref_steps is : %d\n", kref_steps);

    plhs[0] = mxCreateDoubleMatrix(1,Tloop,mxREAL); 
    double *V_trace = mxGetPr(plhs[0]);
    for(t=0;t<Tloop;t++) { V_trace[t] = 0.0; }

    plhs[1] = mxCreateDoubleMatrix(1,Tloop,mxREAL); 
    double *rate1 = mxGetPr(plhs[1]);
    double *count1_per_dt = mxMalloc(Tloop*sizeof(double)); 
    for(t=0;t<Tloop;t++){ count1_per_dt[t] = 0; }

    plhs[2] = mxCreateDoubleMatrix(1,N_total_neurons,mxREAL); 
    double *rates = mxGetPr(plhs[2]);

    plhs[3] = mxCreateDoubleMatrix(1,Tloop,mxREAL); 
    double *I_check = mxGetPr(plhs[3]);

    plhs[4] = mxCreateDoubleMatrix(1,spkAmount,mxREAL); 
    double *spk_index = mxGetPr(plhs[4]);
    plhs[5] = mxCreateDoubleMatrix(1,spkAmount,mxREAL); 
    double *spk_time = mxGetPr(plhs[5]);

    int current_plhs_idx = 6; 

    // --- Declare C Pointers for average weight outputs ---
    // These pointers avg_wXY correspond to plhs[k] which become results.avg_wXY.
    // The calculation assigned to them will make results.avg_wXY store Y_pre -> X_post.
    double *avg_wAA, *avg_wAB, *avg_wAO, *avg_wAU; // Connections TO A (A is POST)
    double *avg_wBA, *avg_wBB, *avg_wBO, *avg_wBU; // Connections TO B (B is POST)
    double *avg_wOA, *avg_wOB, *avg_wOO, *avg_wOU; // Connections TO O (O is POST)
    double *avg_wUA, *avg_wUB, *avg_wUO, *avg_wUU; // Connections TO U (U is POST)

    double *avg_wAI, *avg_wBI, *avg_wOI, *avg_wUI; // Connections TO I (I is POST) from E ({A,B,O,U} PRE)
    double *avg_wIA, *avg_wIB, *avg_wIO, *avg_wIU; // Connections TO E ({A,B,O,U} POST) from I (I PRE)

    // --- Allocate memory for average weight outputs (sequential plhs assignment) ---
    // These C pointer names (avg_wAA, avg_wAB, etc.) are just local handles to the plhs arrays.
    // The crucial part is which calculation fills which plhs slot.

    // E-E: results.avg_wXY means Y_pre -> X_post
    // Connections TO A (A is POST)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wAA = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wAA (A->A)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wAB = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wAB (B->A)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wAO = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wAO (O->A)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wAU = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wAU (U->A)

    // Connections TO B (B is POST)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wBA = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wBA (A->B)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wBB = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wBB (B->B)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wBO = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wBO (O->B)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wBU = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wBU (U->B)

    // Connections TO O (O is POST)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wOA = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wOA (A->O)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wOB = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wOB (B->O)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wOO = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wOO (O->O)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wOU = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wOU (U->O)

    // Connections TO U (U is POST)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wUA = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wUA (A->U)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wUB = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wUB (B->U)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wUO = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wUO (O->U)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wUU = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wUU (U->U)
    
    // E -> I: results.avg_wXI means X_pre -> I_post (I is POST)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wAI = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wAI (A->I)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wBI = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wBI (B->I)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wOI = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wOI (O->I)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wUI = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wUI (U->I)
    
    // I -> E: results.avg_wIX means I_pre -> X_post (X is POST)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wIA = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wIA (I->A)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wIB = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wIB (I->B)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wIO = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wIO (I->O)
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,Tloop_W,mxREAL); avg_wIU = mxGetPr(plhs[current_plhs_idx++]); // For results.avg_wIU (I->U)
    
    plhs[current_plhs_idx] = mxCreateDoubleMatrix(1,N_total_neurons*N_total_neurons,mxREAL);
    double *Conn_output = mxGetPr(plhs[current_plhs_idx++]); // This will be pre,post

    if (nlhs > current_plhs_idx) {
        mexErrMsgIdAndTxt("MyToolbox:mexFunction:TooManyOutputs", 
                          "Too many output arguments requested. Max expected: %d", current_plhs_idx);
    }

    printf("Start looping over time\n");
    for(t=0; t<Tloop; t++)
    {
        if((t%10000)==0){
             mexPrintf("Time: %.2f ms (%d/%d steps), Spikes: %d\n", t*dt, t, Tloop, spkCtr);
        }

        if(t<Ttrain){
            x1 = sigma1 * sqrt(2*tau0) * gasdev(&idum);
            x2 = sigma2 * sqrt(2*tau0) * gasdev(&idum);
        }

        for(n=0;n<N_total_neurons;n++) // Loop over all neurons
        {
            // Update synaptic current decay
            Isyn[n] = Isyn[n] + dt*(-Isyn[n]/tau_syn); 

            // Update STDP traces
            syn_pre[n] += dt*(-syn_pre[n]/tau_pot - syn_pre_exp[n]);
            syn_post[n] += dt*(-syn_post[n]/tau_dep - syn_post_exp[n]);
            syn_pre_exp[n] += dt*(-syn_pre_exp[n]/tau_pot);
            syn_post_exp[n] += dt*(-syn_post_exp[n]/tau_dep); 
            synI_pre[n] += dt*(-synI_pre[n]/tau_I);
            synI_post[n] += dt*(-synI_post[n]/tau_I);

            // Membrane potential dynamics
            if( n < NE_total ){ // Excitatory Neuron
                if(t<Ttrain){ // Training period with correlated noise
                    double common_input_noise = 0;
                    double variance_reduction_for_xi = 0;

                    if (n >= popA_start && n < popA_end) { // Exclusive A: receives x1
                        common_input_noise = x1;
                        variance_reduction_for_xi = sigma1*sigma1;
                    }
                    else if (n >= popB_start && n < popB_end) { // Exclusive B: receives x2
                        common_input_noise = x2;
                        variance_reduction_for_xi = sigma2*sigma2;
                    }
                    else if (n >= popO_start && n < popO_end) { // Overlap O: receives x1 + x2
                        common_input_noise = x1 + x2;
                        variance_reduction_for_xi = sigma1*sigma1 + sigma2*sigma2; 
                    }
                    // Population U (unassigned) gets no assembly-specific common noise here
                    // Its variance_reduction_for_xi remains 0, common_input_noise remains 0.
                    
                    double sigma_eff_sq = sigma*sigma - variance_reduction_for_xi;
                    if (sigma_eff_sq < 0) sigma_eff_sq = 0; 
                    xi = sqrt(sigma_eff_sq) * sqrt(2*tau0) * gasdev(&idum);
                    V[n] = V0[n] + (dt/tau0)*( (E0 - V0[n]) + DeltaT*exp( (V0[n]-VT) /DeltaT) + tau0 * Isyn[n]/tau_syn + mu_in) + (sqrt(dt)/tau0)*(xi + common_input_noise) ;
                }
                else{ // After training period, all E-neurons get independent noise
                    xi = sigma * sqrt(2*tau0) * gasdev(&idum);
                    V[n] = V0[n] + (dt/tau0)*( (E0 - V0[n]) + DeltaT*exp( (V0[n]-VT) /DeltaT) + tau0 * Isyn[n]/tau_syn + mu_in) + (sqrt(dt)/tau0)*(xi) ;
                }
            } 
            else { // Inhibitory Neuron
                xi = sigma * sqrt(2*tau0) * gasdev(&idum); 
                V[n] = V0[n] + (dt/tau0)*( (E0 - V0[n]) + DeltaT*exp( (V0[n]-VT) /DeltaT) + tau0 * Isyn[n]/tau_syn + mu_in) + (sqrt(dt)/tau0)*(xi) ;
            }

            // Refractory period
            if(t*dt - tlast[n] <= ref && tlast[n] >= 0) // tlast[n] is actual time in ms
            {
                V[n] = Vre;
            }
            
            // Spike generation
            if(V[n]>=Vth) 
            {
                V[n]=Vre; // Reset potential (Simplified: directly to Vre after spike)
                tlast[n] = t*dt; // Store spike time in ms

                spk_num[n] += 1;
                count1_per_dt[t] += 1; 

                if(spkCtr < spkAmount){ 
                    spk_index[spkCtr] = (double)n+1; // 1-based index for MATLAB
                    spk_time[spkCtr] = t*dt;
                    spkCtr += 1;
                } else if (spkCtr == spkAmount) { 
                    mexWarnMsgIdAndTxt("MyToolbox:mexFunction:SpikeBufferFull", 
                                       "Spike buffer is full. Not all spikes will be recorded.");
                    spkCtr++; 
                }

                // Update STDP traces for the firing neuron 'n'
                syn_pre[n] += tau_pot;       // Pre-synaptic trace update for outgoing synapses
                syn_post[n] += tau_dep_shift; // Post-synaptic trace update for incoming synapses
                syn_pre_exp[n] += 1;
                syn_post_exp[n] += 1;
                synI_pre[n] += 1;          // For iSTDP
                synI_post[n] += 1;         // For iSTDP
            }

            V0[n] = V[n]; // Update V0 for next time step

        }

        // =============================================================
        // LOOP 2: SYNAPTIC TRANSMISSION AND PLASTICITY
        // =============================================================
        for(n=0; n<N_total_neurons; n++)
        {
            // Check if neuron 'n' fired in this timestep
            if(tlast[n] == t*dt) // This neuron just fired
            {
                // Update synaptic currents of postsynaptic neurons
                // This happens in a separate loop to avoid same-timestep effects
                for(k=0; k<N_total_neurons; k++){ // k is post_idx
                    if(Conn[n*N_total_neurons+k]!=0){ 
                        Isyn[k] += Conn[n*N_total_neurons+k];
                    }
                }
                // // Update synaptic currents of postsynaptic neurons
                // // Conn is (pre, post), so n is pre_idx
                // for(k=0;k<N_total_neurons;k++){ // k is post_idx
                //     if(Conn[n*N_total_neurons+k]!=0){ 
                //         Isyn[k] += Conn[n*N_total_neurons+k];
                //     }
                // }
                
                // Apply STDP rules
                // Neuron 'n' is the one that just fired.
                if (n < NE_total) { // Firing neuron 'n' is EXCITATORY
                    // Iterate over other EXCITATORY neurons 'k' for E-E plasticity
                    for (k = 0; k < NE_total; k++){ 
                        // Case 1: n is PRESYNAPTIC to k (n -> k)
                        // Conn index is (n, k)
                        if (Conn_input[n*N_total_neurons+k] > 0 && Conn0[n*N_total_neurons+k] < wmaxEE && Conn0[n*N_total_neurons+k] > 0){
                            Conn[n*N_total_neurons+k] = Conn0[n*N_total_neurons+k] + Fdep*syn_post[k]; // Depression based on post-neuron k's trace
                            Conn0[n*N_total_neurons+k] = Conn[n*N_total_neurons+k];
                        }
                        // Case 2: n is POSTSYNAPTIC to k (k -> n)
                        // Conn index is (k, n)
                        if (Conn_input[k*N_total_neurons+n] > 0 && Conn0[k*N_total_neurons+n] < wmaxEE && Conn0[k*N_total_neurons+n] > 0){
                                Conn[k*N_total_neurons+n] = Conn0[k*N_total_neurons+n] + Fpot*syn_pre[k]; // Potentiation based on pre-neuron k's trace
                                Conn0[k*N_total_neurons+n] = Conn[k*N_total_neurons+n];
                        }                            
                    }
                    // Update I->E synapses where E neuron 'n' is POSTSYNAPTIC (k_I -> n_E)
                    // k is INHIBITORY (presynaptic), n is EXCITATORY (postsynaptic)
                    for(k=NE_total; k<N_total_neurons; k++){ 
                        // Conn index is (k, n) for k_I -> n_E
                        if(Conn_input[k*N_total_neurons+n] < 0 && Conn0[k*N_total_neurons+n] > wmaxEI){ 
                                Conn[k*N_total_neurons+n] = fmax(Conn0[k*N_total_neurons+n] + FI*synI_pre[k], wmaxEI); // Uses pre-trace of I cell k
                                Conn0[k*N_total_neurons+n] = Conn[k*N_total_neurons+n];
                        }
                    }
                } 
                else { // Firing neuron 'n' is INHIBITORY
                    // Update I->E synapses where I neuron 'n' is PRESYNAPTIC (n_I -> k_E)
                    // n is INHIBITORY (presynaptic), k is EXCITATORY (postsynaptic)
                    for (k = 0; k < NE_total; k++){ 
                        // Conn index is (n, k) for n_I -> k_E
                        if (Conn_input[n*N_total_neurons+k] < 0){ 
                            if (Conn0[n*N_total_neurons+k] < 0 && Conn0[n*N_total_neurons+k] > wmaxEI){ 
                                Conn[n*N_total_neurons+k] = fmax(Conn0[n*N_total_neurons+k] + FI*synI_post[k], wmaxEI); // Uses post-trace of E cell k
                                Conn0[n*N_total_neurons+k] = Conn[n*N_total_neurons+k];
                            }
                        }                              
                    }
                    // Additional non-Hebbian depression for I->E synapses from firing I neuron 'n'
                    // n is INHIBITORY (presynaptic), k is EXCITATORY (postsynaptic)
                    for (k = 0; k < NE_total; k++){ 
                        // Conn index is (n, k) for n_I -> k_E
                        if (Conn_input[n*N_total_neurons+k] < 0){ 
                            if (Conn0[n*N_total_neurons+k] < 0 && Conn0[n*N_total_neurons+k] > wmaxEI){ 
                                Conn[n*N_total_neurons+k] = fmin(Conn0[n*N_total_neurons+k] - 2*FI*tau_I*rE_bar, 0); 
                                Conn0[n*N_total_neurons+k] = Conn[n*N_total_neurons+k];
                            }
                        }                              
                    }
                } // End STDP rules application
            } // End spike handling

        }//end of neuron loop

        // Record voltage and current for a specific neuron (e.g., neuron 3, ensure it's valid)
        int trace_neuron_idx = 3; 
        if (NE_total > 0 && trace_neuron_idx >= NE_total) trace_neuron_idx = 0; // If E neurons exist but 3 is out of E range, trace neuron 0
        else if (NE_total == 0 && N_total_neurons > 0) trace_neuron_idx = 0; // If no E neurons, trace neuron 0
        else if (trace_neuron_idx >= N_total_neurons) trace_neuron_idx = N_total_neurons > 0 ? 0 : -1; // Fallback

        if (trace_neuron_idx != -1) {
             V_trace[t] = V[trace_neuron_idx]; 
             I_check[t] = Isyn[trace_neuron_idx];
        }

        // Calculate and store sum of weights at specified intervals
        if((t%dt_w)==0){
            count_W = (int)(t/dt_w);
            // --- Average Weight Calculations ---
            // For C variable avg_wPX (which corresponds to plhs[idx] and then results.avg_wPX):
            // This variable will store sum of connections for X_PRE -> P_POST
            // Conn matrix is Conn(PRE, POST) from MATLAB.
            // To access Conn(PRE, POST) with 0-indexed pre=n1, post=n2 from column-major array: use Conn[n2*N_total_neurons+n1]

            // Connections TO A (A is POST)
            // results.avg_wAA stores A_pre -> A_post
            w_temp = 0; for(n1=popA_start; n1<popA_end; n1++){ for(n2=popA_start; n2<popA_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wAA[count_W] = w_temp; //
            // results.avg_wAB stores B_pre -> A_post
            w_temp = 0; for(n1=popB_start; n1<popB_end; n1++){ for(n2=popA_start; n2<popA_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wAB[count_W] = w_temp; //
            // results.avg_wAO stores O_pre -> A_post
            w_temp = 0; for(n1=popO_start; n1<popO_end; n1++){ for(n2=popA_start; n2<popA_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wAO[count_W] = w_temp; //
            // results.avg_wAU stores U_pre -> A_post
            w_temp = 0; for(n1=popU_start; n1<popU_end; n1++){ for(n2=popA_start; n2<popA_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wAU[count_W] = w_temp; //

            // Connections TO B (B is POST)
            // results.avg_wBA stores A_pre -> B_post
            w_temp = 0; for(n1=popA_start; n1<popA_end; n1++){ for(n2=popB_start; n2<popB_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wBA[count_W] = w_temp; //
            // results.avg_wBB stores B_pre -> B_post
            w_temp = 0; for(n1=popB_start; n1<popB_end; n1++){ for(n2=popB_start; n2<popB_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wBB[count_W] = w_temp; //
            // results.avg_wBO stores O_pre -> B_post
            w_temp = 0; for(n1=popO_start; n1<popO_end; n1++){ for(n2=popB_start; n2<popB_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wBO[count_W] = w_temp; //
            // results.avg_wBU stores U_pre -> B_post
            w_temp = 0; for(n1=popU_start; n1<popU_end; n1++){ for(n2=popB_start; n2<popB_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wBU[count_W] = w_temp; //

            // Connections TO O (O is POST)
            // results.avg_wOA stores A_pre -> O_post
            w_temp = 0; for(n1=popA_start; n1<popA_end; n1++){ for(n2=popO_start; n2<popO_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wOA[count_W] = w_temp; //
            // results.avg_wOB stores B_pre -> O_post
            w_temp = 0; for(n1=popB_start; n1<popB_end; n1++){ for(n2=popO_start; n2<popO_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wOB[count_W] = w_temp; //
            // results.avg_wOO stores O_pre -> O_post
            w_temp = 0; for(n1=popO_start; n1<popO_end; n1++){ for(n2=popO_start; n2<popO_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wOO[count_W] = w_temp; //
            // results.avg_wOU stores U_pre -> O_post
            w_temp = 0; for(n1=popU_start; n1<popU_end; n1++){ for(n2=popO_start; n2<popO_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wOU[count_W] = w_temp; //

            // Connections TO U (U is POST)
            // results.avg_wUA stores A_pre -> U_post
            w_temp = 0; for(n1=popA_start; n1<popA_end; n1++){ for(n2=popU_start; n2<popU_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wUA[count_W] = w_temp; //
            // results.avg_wUB stores B_pre -> U_post
            w_temp = 0; for(n1=popB_start; n1<popB_end; n1++){ for(n2=popU_start; n2<popU_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wUB[count_W] = w_temp; //
            // results.avg_wUO stores O_pre -> U_post
            w_temp = 0; for(n1=popO_start; n1<popO_end; n1++){ for(n2=popU_start; n2<popU_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wUO[count_W] = w_temp; //
            // results.avg_wUU stores U_pre -> U_post
            w_temp = 0; for(n1=popU_start; n1<popU_end; n1++){ for(n2=popU_start; n2<popU_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wUU[count_W] = w_temp; //

            // --- E-I and I-E Connections ---
            // Variable avg_wXI means X_PRE -> I_POST (I is POST)
            // results.avg_wAI stores A_pre -> I_post
            w_temp = 0; for(n1=popA_start; n1<popA_end; n1++){ for(n2=popI_start; n2<popI_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wAI[count_W] = w_temp; //
            // results.avg_wBI stores B_pre -> I_post
            w_temp = 0; for(n1=popB_start; n1<popB_end; n1++){ for(n2=popI_start; n2<popI_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wBI[count_W] = w_temp; //
            // results.avg_wOI stores O_pre -> I_post
            w_temp = 0; for(n1=popO_start; n1<popO_end; n1++){ for(n2=popI_start; n2<popI_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wOI[count_W] = w_temp; //
            // results.avg_wUI stores U_pre -> I_post
            w_temp = 0; for(n1=popU_start; n1<popU_end; n1++){ for(n2=popI_start; n2<popI_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wUI[count_W] = w_temp; //

            // Variable avg_wIX means I_PRE -> X_POST (X is POST)
            // results.avg_wIA stores I_pre -> A_post
            w_temp = 0; for(n1=popI_start; n1<popI_end; n1++){ for(n2=popA_start; n2<popA_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wIA[count_W] = w_temp; //
            // results.avg_wIB stores I_pre -> B_post
            w_temp = 0; for(n1=popI_start; n1<popI_end; n1++){ for(n2=popB_start; n2<popB_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wIB[count_W] = w_temp; //
            // results.avg_wIO stores I_pre -> O_post
            w_temp = 0; for(n1=popI_start; n1<popI_end; n1++){ for(n2=popO_start; n2<popO_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wIO[count_W] = w_temp; //
            // results.avg_wIU stores I_pre -> U_post
            w_temp = 0; for(n1=popI_start; n1<popI_end; n1++){ for(n2=popU_start; n2<popU_end; n2++){ w_temp += Conn[n2*N_total_neurons+n1]; }} avg_wIU[count_W] = w_temp; //
        } // End of weight saving block
    }// end of the time loop

    mexPrintf("End of simulation. Total spikes recorded: %d\n", spkCtr > spkAmount ? spkAmount : spkCtr);

    int spk_num_total=0;
    for(n=0;n<N_total_neurons;n++){
        spk_num_total += spk_num[n];
    }
    if (N_total_neurons > 0 && time_length > 0) {
        double overall_firing_rate = ((double)spk_num_total)/(double)N_total_neurons * 1000.0 / time_length; 
        mexPrintf("Overall average firing rate: %f Hz\n", overall_firing_rate);
    }
    
    for(t=0;t<Tloop;t++){
        if (N_total_neurons > 0 && dt > 0) {
            rate1[t] = count1_per_dt[t] / ( (dt/1000.0) * N_total_neurons ); 
        } else {
            rate1[t] = 0;
        }
    }

    for(n=0;n<N_total_neurons;n++){
        if (time_length > 0) {
            rates[n] = spk_num[n]*1000.0/time_length; 
        } else {
            rates[n] = 0;
        }
    }

    // Output the final Connection matrix (still pre,post)
    for(n=0;n<N_total_neurons;n++){
        for(k=0;k<N_total_neurons;k++){
            Conn_output[n*N_total_neurons+k] = Conn[n*N_total_neurons+k];
        }
    }

    mxFree(V); mxFree(V0); mxFree(tlast); mxFree(Isyn); mxFree(spk_num);
    mxFree(Conn); mxFree(Conn0);
    mxFree(syn_pre); mxFree(syn_pre0); mxFree(syn_post); mxFree(syn_post0);
    mxFree(syn_pre_exp); mxFree(syn_post_exp);
    mxFree(synI_pre); mxFree(synI_pre0); mxFree(synI_post); mxFree(synI_post0);
    mxFree(count1_per_dt);
}

// ran2 and gasdev functions remain unchanged
double ran2(long *idum)
{
    int j;
    long k;
    static long idum2=123456789;
    static long iy=0;
    static long iv[NTAB];
    float temp;
    
    if (*idum <= 0) {
        if (-(*idum) < 1) *idum=1;
        else *idum = -(*idum);
        idum2=(*idum);
        for (j=NTAB+7;j>=0;j--) {
            k=(*idum)/IQ1;
            *idum=IA1*(*idum-k*IQ1)-k*IR1;
            if (*idum < 0) *idum += IM1;
            if (j < NTAB) iv[j] = *idum;
        }
        iy=iv[0];
    }
    k=(*idum)/IQ1;
    *idum=IA1*(*idum-k*IQ1)-k*IR1;
    if (*idum < 0) *idum += IM1;
    k=idum2/IQ2;
    idum2=IA2*(idum2-k*IQ2)-k*IR2;
    if (idum2 < 0) idum2 += IM2;
    j=iy/NDIV;
    iy=iv[j]-idum2;
    iv[j] = *idum;
    if (iy < 1) iy += IMM1;
    if ((temp=AM*iy) > RNMX) return RNMX; 
    else return temp;
}

double gasdev(long *idum)
{
    static int iset=0;
    static float gset;
    float fac,rsq,v1,v2;
    
    if (*idum < 0) iset=0; 
    if  (iset == 0) {
        do {
            v1=2.0*ran2(idum)-1.0;
            v2=2.0*ran2(idum)-1.0;
            rsq=v1*v1+v2*v2;
        } while (rsq >= 1.0 || rsq == 0.0);
        fac=sqrt(-2.0*log(rsq)/rsq);
        gset=v1*fac;
        iset=1; 
        return v2*fac;
    } else { 
        iset=0; 
        return gset; 
    }
}