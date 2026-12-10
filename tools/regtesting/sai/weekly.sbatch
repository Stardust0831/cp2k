#!/usr/bin/env bash
#SBATCH --job-name=cp2k-weekly-gpu
#SBATCH --partition=16V100
#SBATCH --qos=rush-gpu
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --gpus-per-node=4
#SBATCH --mem=120G
#SBATCH --time=20
#SBATCH --array=0-3%1
#SBATCH --export=NIL
set -eo pipefail
umask 077
export HOME=/org/org-open-sai/cp2k-ci
export PATH=/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin
source /etc/profile.d/lmod.sh
module purge
module use /opt/modules/modulefiles/devtools /opt/modules/modulefiles/apps
module load apptainer/1.4.4 openmpi/5.0.10-nvhpc26.3-gnu-cuda12-auto
set -u
cd "$SLURM_ARRAY_TASK_ID"
mkdir -p mpi-work
args=(apptainer exec --nv --cleanenv --no-home --no-mount bind-paths,home,cwd,tmp,hostfs)
for path in /usr /lib /lib64 /opt/devtools; do args+=(--bind "$path:$path:ro"); done
args+=(--bind "$PWD:/bench:rw" --pwd /bench --env TMPDIR=/bench/mpi-work --env "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:?}")
/usr/bin/time -o sif.seconds -f %e "${args[@]}" "$1" bash --noprofile --norc -ec '
  driver=${LD_LIBRARY_PATH:-}
  source "$1/share/sai/runtime-env.sh"
  export LD_LIBRARY_PATH="$LD_LIBRARY_PATH${driver:+:$driver}"
  export CP2K_DATA_DIR="$1/share/cp2k/data" OMP_NUM_THREADS=4 OMP_PLACES=cores OMP_PROC_BIND=close
  input=(*.inp)
  /usr/bin/time -o mpi.seconds -f %e "$2" -np 4 --mca plm isolated --mca ras ^slurm --host localhost:16 \
    --map-by ppr:4:node:pe=4 --bind-to core bash -ec '\''IFS=, read -ra devices <<< "$CUDA_VISIBLE_DEVICES"
      [[ ${#devices[@]} -eq 4 ]]
      export CUDA_VISIBLE_DEVICES="${devices[$OMPI_COMM_WORLD_LOCAL_RANK]}"
      exec "$@"'\'' rank "$1/bin/cp2k.psmp" -i "${input[0]}" -o output.log
' bash "$2" "$(command -v mpirun)"
python3 - <<'PY'
import json
import math
from pathlib import Path
import re
text = Path("output.log").read_text()
if ("PROGRAM ENDED AT" not in text or "SCF run converged" not in text
        or re.search(r"SCF run NOT converged", text, re.I) or "ATOMIC FORCES" not in text.upper()):
    raise SystemExit("missing converged energy/force calculation")
energy = float(re.findall(r"^\s*ENERGY\|.*?\s([-+\d.Ee]+)\s*$", text, re.M)[-1])
seconds = float(re.findall(r"^\s*CP2K\s+1\s+.*?\s([\d.]+)\s*$", text, re.M)[-1])
if not math.isfinite(energy) or not math.isfinite(seconds) or seconds <= 0:
    raise SystemExit("invalid energy or timing")
sif_seconds = float(Path("sif.seconds").read_text())
mpi_seconds = float(Path("mpi.seconds").read_text())
Path("result.json").write_text(json.dumps(dict(energy=energy, seconds=seconds,
    sif_seconds=sif_seconds, mpi_seconds=mpi_seconds)) + "\n")
PY
