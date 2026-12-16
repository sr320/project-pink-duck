# Shared settings for the raven scripts (source this; do not run it).
# Paths follow project-nama-cush and project-herring-copy. Override any of them
# in the environment before calling a script, e.g. THREADS=24 bash 03-gate-a.sh
set -euo pipefail

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
W=${PINKDUCK_WORK:-/home/shared/16TB_HDD_01/$USER/pink-duck}      # scratch; not safe until on gannet
GHOST=${GANNET_HOST:-sr320@gannet.fish.washington.edu}
GPATH=/volume1/v1_web/project-pink-duck
GANNET=$GHOST:$GPATH
GURL=https://gannet.fish.washington.edu/v1_web/project-pink-duck
BIOPROJECT=PRJNA899931
THREADS=${THREADS:-24}
GENOME=GCF_002022765.2_C_virginica-3.0
KRAKEN_DB=${KRAKEN_DB:-}            # a Kraken2 standard database directory; 00-setup.sh looks for one
SORTMERNA_DB=${SORTMERNA_DB:-}      # an rRNA reference FASTA for SortMeRNA; optional

# Tools come from the conda env `pinkduck` (code/raven/environment.yml) if it exists,
# otherwise from PATH. 00-setup.sh reports what is missing.
if [ -z "${PINKDUCK_NO_CONDA:-}" ]; then
  for c in "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/miniconda3" /home/shared/miniforge3; do
    if [ -d "$c/envs/pinkduck/bin" ]; then export PATH="$c/envs/pinkduck/bin:$PATH"; break; fi
  done
fi

need() { local miss=0; for t in "$@"; do command -v "$t" >/dev/null || { echo "MISSING tool: $t" >&2; miss=1; }; done; return $miss; }
log()  { echo "[$(date '+%F %T')] $*"; }
# column <name> of metadata/samples.tsv for one oyster:  col BC.7.1 rna_run
col()  { awk -F'\t' -v s="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i; next} $1==s{print $k}' "$REPO/metadata/samples.tsv"; }
all_samples() { awk -F'\t' 'NR>1{print $1}' "$REPO/metadata/samples.tsv"; }
commit() { git -C "$REPO" rev-parse --short HEAD 2>/dev/null || echo unknown; }
# read count of a FASTQ file
nreads() { seqkit stats -T "$1" | awk 'NR==2{print $4}'; }
