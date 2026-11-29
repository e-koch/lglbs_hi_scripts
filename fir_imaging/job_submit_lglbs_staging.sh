#!/bin/bash
#SBATCH --time=72:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=16
#SBATCH --job-name=lglbs-staging-%J
#SBATCH --output=lglbs-staging-%J.out
#SBATCH --mail-user=ekoch@ualberta.ca
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL


# For now, just pass the target name from the cmd line with sbatch.
# Will want the ability to pass an array of target names later.
#   sbatch job_submit_lglbs_staging.sh m33 A+B+C+D      # M33 HI products
#   sbatch job_submit_lglbs_staging.sh m33oh A+B+C+D    # M33 OH products (own velocity window)
export target_name=$1
export config_name=$2


export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK


# module load StdEnv
# module load qt

# source /home/ekoch/.bashrc

# export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$HOME/usr/

# export CASALD_LIBRARY_PATH=$LD_LIBRARY_PATH

# python 3.13 venv
module load StdEnv/2023

module load python/3.13

# ipython/numpy/scipy/mpl
module load scipy-stack

source $HOME/venv_phangs_pipeline/bin/activate


# Ensure no time overlap in job start times
python3 -c "import time, random; time.sleep(random.randint(2, 120))"

export data_path="/home/ekoch/scratch/VLAXL_imaging/MeasurementSets/"

# export casa_executable="/home/ekoch/casa-6.6.1-17-pipeline-2024.1.0.8/bin/casa"
export casa_script="/home/ekoch/lglbs_hi_scripts/fir_imaging/run_lglbs_line_staging.py"
# export casa_job_config_file=/home/ekoch/lglbs_hi_scripts/fir_imaging/line_staging_imaging.${SLURM_ARRAY_TASK_ID}.jobconfig.txt


# Step 1: Check if we need to untar the MSs
# Set variable to current working directory
curr_dir=$(pwd)

# Folder in MeasurementSets/ holding the target's MSs. Targets that reuse another target's MSs
# (same paths in ms_file_key.txt) map to that folder: m33oh = the M33 OH lines with their own
# velocity window (see target_definitions.txt), staged from the m33 MSs.
case "$target_name" in
    m33oh) data_dir=m33 ;;
    *)     data_dir=$target_name ;;
esac

cd "$data_path" || exit 1

if [ ! -d "$data_dir" ]; then
    echo "No folder $data_path$data_dir. Restore from project/nearline first with globus" >&2
    exit 1
fi

cd "$data_dir" || exit 1
# Loop through all tar files, untar them, and delete them (only once the untar succeeded).
# The lock keeps two jobs on the same folder (e.g. m33 and m33oh) from untarring the same file.
shopt -s nullglob
(
    flock 9
    for filename in *.tar; do
        echo "Untarring $filename"
        tar -xf "$filename" && rm "$filename"
    done
) 9>.untar.lock

cd "$curr_dir" || exit 1

# Step 2: Run CASA to do staging.
# xvfb-run -a $casa_executable --rcdir ~/.casa --nologger --nogui --log2term -c $casa_script $target_name $config_name
python $casa_script $target_name $config_name
