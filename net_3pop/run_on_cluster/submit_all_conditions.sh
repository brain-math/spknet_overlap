#!/bin/bash
# Master script to submit all 4 conditions

echo "Submitting all net_3pop simulation conditions..."

# Submit all 4 conditions
echo "Submitting small network with symmetric STDP..."
sbatch submit_small_sym.sh

echo "Submitting small network with asymmetric STDP..."
sbatch submit_small_asym.sh

echo "Submitting large network with symmetric STDP..."
sbatch submit_large_sym.sh

echo "Submitting large network with asymmetric STDP..."
sbatch submit_large_asym.sh

echo "All jobs submitted!"
echo ""
echo "To check job status: squeue -u $USER"
echo "To check results: ls -la ../results/"
echo "To check logs: ls -la ../logs/"