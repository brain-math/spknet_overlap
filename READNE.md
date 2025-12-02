# SpkNet_Overlap_STDP / net_3pop

Spiking network model with overlapping assemblies (A, O, B, U) and inhibitory population I. MATLAB scripts orchestrate simulations via C/MEX cores and compare weight dynamics to theory.

## Repo Layout
- startup.m – adds `src/` and `tests/` to the MATLAB path.
- src/
  - core/: main scripts for simulations and theory comparison.
  - config/: parameter builders for network, neurons, STDP, and simulation timing.
  - sim/: MATLAB wrappers around MEX simulation kernels.
  - analysis/: basic spike/weight analyses.
  - theory/: mean-field and ODE tools for theoretical predictions.
  - plot/: plotting utilities for weights and theory-vs-simulation.
  - lib/: helper MATLAB functions plus C/MEX sources/binaries.
- test_code/: batch wrappers and SLURM submission scripts.
- results/, logs/: output and log destinations (empty placeholders here).

## Typical Workflow
1) Configure parameters (`set_network_parameters*_`, `set_neuron_parameters`, `set_simulation_parameters`, `set_stdp_parameters`).
2) Build initial connectivity (`generate_connection_matrix`).
3) Run simulation (`run_network_simulation`) which calls `netsim_sym_stdp` or `netsim_asym_stdp` MEX cores.
4) Analyze (`calculate_firing_rates`) and visualize (`plot_weight_evolution`).
5) Compare to theory (mean-field rates, modulation, STDP integrals, ODEs) via `compute_sim_and_theory_save.m`.
6) Batch runs: `test_code/run_simulation_with_seed` and `submit_*.sh`.

## Key MATLAB Functions
- core/main_simulation_and_analysis.m – runs full sim + analysis with two-pop parameter set.
- core/main_compute_training.m – similar flow using default network params.
- core/main_theory_comparison.m – derives mean-field rates from sim output, computes modulation/STDP integrals, runs ODE weight dynamics, plots theory vs sim (uses `simulate_weight_dynamics_ode`, `calculate_*` functions).
- config/set_network_parameters(.m|_2pop.m) – defines population sizes, base weights, and assembly-specific J values (A/O/B/U/I). `_2pop` sets NU=0 for two-assembly cases. `set_network_parameters_old` is legacy.
- config/set_neuron_parameters.m – EIF/LIF neuron constants; adds sigma1/sigma2 in scripts for structured noise.
- config/set_simulation_parameters.m – sim duration, dt, seed (seconds → ms conversion).
- config/set_stdp_parameters.m – symmetric/asymmetric eSTDP and iSTDP constants (max weights, kernels).
- sim/generate_connection_matrix.m – builds weighted adjacency with population-specific strengths and removes self-connections.
- sim/run_network_simulation.m – parameter checks, packs vectors, and calls `netsim_sym_stdp`/`netsim_asym_stdp` MEX; returns spike times, averaged weights, final connectivity.
- analysis/calculate_firing_rates.m – per-neuron and per-population firing rates.
- plot/plot_weight_evolution.m – normalizes avg weight sums to per-synapse values and plots E↔E, E→I, I→E time courses.
- plot/plot_theory_vs_sim.m – overlays ODE predictions vs simulation weights for all population pairs.
- theory/calculate_mean_field_rates.m – iterative mean-field fixed point using EIF steady-state.
- theory/calculate_eif_modulation.m – per-neuron susceptibility/auto-correlation spectra via `Nov20_2019_EIF_mod_fpt_th` MEX.
- theory/calculate_eif_modulation_mean.m – same but using mean E/I inputs (faster coarse approximation).
- theory/calculate_stdp_integrals*.m – compute motif integrals (S, SF, SB, higher-order terms) from modulation and synaptic filter.
- theory/simulate_weight_dynamics_ode.m – Euler integration of motif-based weight ODEs for all E↔E and E/I connections (uses computed integrals and rates).
- theory/compute_equilibrium_wEI_multi.m – bisection to set inhibitory weights to hit target E firing rate for A/O/B/U; helper `compute_population_rate` and `find_weight_by_bisection`.
- lib/FourierTransform.m – centered FFT/IFFT helper.
- lib/Matrix_FixIndegree.m – generates fixed in-degree connection matrices.
- lib/Search_Input.m – bisection search for input current achieving a target firing rate via EIF steady-state.
- lib/save_data.m – saves simulation + analysis structs.
- lib/check_motif_terms.m – prints/plots motif contributions (function name inside is `check_motif_terms_polished`, so caller needs updating).
- lib C/MEX: `netsim_sym_stdp*.c`, `netsim_asym_stdp*.c`, `spknet_stdp_sst_sim.c`, `Aug17_2020_old_STDP.c`, EIF response/modulation kernels (`Jun21_2019_EIF_*`, `Nov18_2019_EIF_SigmaMod.c`, `Nov20_2019_EIF_mod_fpt_th.m`), etc.; compiled `.mexmaci64/.mexmaca64` binaries are present.

## Running Notes
- Call `startup` to add paths.
- Mex all the .c helper functions in `net_3pop/src/lib`
- Run `compute_sim_and_theory_save.m` to run a single simulation and compute the theoretical estimation of weight evoluiton for one realization, the script will plot a figure of excitatory weights and a figure of inhibitory weights, data will be saved in 'net_3pop/results/figs'
- To reproduce the data in paper, run the `run_simulation_with_seed.m` on clusters to get 41 realizations (task_id = 0-40 used as seed to produce the same results)


