# Settings of ecotypes_run.sh. Copy to config.sh, edit, and source it before running
# (slurm/pyrene.sbatch sources config.sh from the repository, or the file in $ECOTYPES_CONFIG).

# Tools: put the environment(s) with skani, prodigal, mmseqs, hmmsearch, diamond, mafft,
# iqtree and python3 + pandas first in the PATH (see envs/ecotypes.yml).
export PATH=$HOME/envs/ecotypes/bin:$PATH

# Hydrocarbon marker databases (the same as mag-pipeline --canthyd_db and --hadeg_db)
export CANTHYD_HMM=/path/to/canthyd/CANT-HYD.hmm     # https://github.com/dgittins/CANT-HYD-HydrocarbonBiodegradation
export HADEG_DIR=/path/to/HADEG                       # clone of https://github.com/jarojasva/HADEG
export HADEG_ID=50                                    # DIAMOND identity (%)
export HADEG_COV=70                                   # query and subject coverage (%)

# Threads (default: SLURM_CPUS_PER_TASK, or 4)
# export CPUS=16

# 1 = keep genomes/, proteins/ and genes/ in the output directory (default: deleted at the end)
# export KEEP=0

# IQ-TREE random seed (default 1): the same seed gives the same tree
# export SEED=1
