#!/bin/bash
#SBATCH --job-name=net_3pop_sim
#SBATCH --account=pi-bdoiron
#SBATCH --partition=caslake
#SBATCH --array=0-40                
#SBATCH --time=06:00:00                    
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=6G                   
#SBATCH --output=../logs/sim_%A_%a.out
#SBATCH --error=../logs/sim_%A_%a.err

# Load MATLAB and run simulation
module load matlab
cd /project/bdoiron/xinruo/overlap/net_3pop/test_code
mkdir -p ../results ../logs

matlab -nodisplay -nosplash -r "run_simulation_with_seed('$SLURM_ARRAY_TASK_ID', 'large', 'asym'); exit"