#!/bin/bash
#SBATCH -p cpu-spot
#SBATCH -J severson-elp-v2
#SBATCH --time=02:00:00
#SBATCH --mem=0
#SBATCH --cpus-per-task=2
#SBATCH --requeue
#SBATCH -o logs/severson_v2_%j.out
# Downloads the three Severson batch files to node-local scratch, hashes them, runs the pipeline,
# keeps only features/results in the cluster home.  Raw files live ONLY in $SCRATCH (deleted at job end)
# and are also removed explicitly by the EXIT trap.
set -uo pipefail
H=$HOME/severson
OUT=$H/results_v2_${SLURM_JOB_ID}
mkdir -p "$OUT"
RAW="${SCRATCH:-$TMPDIR}/raw"; mkdir -p "$RAW"
echo "job $SLURM_JOB_ID node $(hostname) $(date -u +%FT%TZ)  raw dir: $RAW"; df -h "$RAW" | tail -1
cleanup(){ rm -rf "$RAW"; echo "cleanup: raw dir removed: $([ -e "$RAW" ] && echo NO || echo yes) $(date -u +%FT%TZ)"; }
trap cleanup EXIT
declare -A ID=( [2017-05-12]=5c86c0b5fa2ede00015ddf66 [2017-06-30]=5c86bf13fa2ede00015ddd82 [2018-04-12]=5c86bd64fa2ede00015ddbb2 )
declare -A SZ=( [2017-05-12]=3025320241 [2017-06-30]=2007331155 [2018-04-12]=3236690412 )
# --- environment (counted in the job time): Python 3.12 venv with the same versions I tested locally
T00=$(date +%s)
cd $H
if [ ! -x venv/bin/python ]; then
  $HOME/battery-sweep/uvenv/bin/uv venv --python 3.12 venv || { echo "VENV FAILED"; exit 2; }
fi
$HOME/battery-sweep/uvenv/bin/uv pip install -q --python venv/bin/python numpy==2.5.5 scipy==1.18.1 h5py==3.16.0 scikit-learn==1.10.0 || { echo "PIP FAILED"; exit 2; }
venv/bin/python -c "import numpy,scipy,h5py,sklearn,sys;print('env ok',sys.version.split()[0],numpy.__version__,scipy.__version__,h5py.__version__,sklearn.__version__)" || exit 2
echo "env setup s: $(( $(date +%s)-T00 ))"
T0=$(date +%s)
for k in 2017-05-12 2017-06-30 2018-04-12; do
  f="$RAW/${k}.mat"; s=$(date +%s)
  curl -sSL --fail --retry 3 --retry-delay 10 -o "$f" "https://data.matr.io/1/api/v1/file/${ID[$k]}/download" || { echo "DOWNLOAD FAILED $k"; exit 2; }
  got=$(stat -c %s "$f"); echo "downloaded $k: $got bytes (expected ${SZ[$k]}) in $(( $(date +%s)-s )) s"
  [ "$got" = "${SZ[$k]}" ] || { echo "SIZE MISMATCH $k"; exit 2; }
done
echo "download total s: $(( $(date +%s)-T0 ))"
T1=$(date +%s)
python3 - "$RAW" "$OUT/file_sha256.json" <<'PY'
import hashlib, json, sys, os
raw, out = sys.argv[1:3]
res = {}
for k in ["2017-05-12", "2017-06-30", "2018-04-12"]:
    p = os.path.join(raw, k + ".mat"); h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""): h.update(b)
    res[k + ".mat"] = dict(sha256=h.hexdigest(), bytes=os.path.getsize(p))
json.dump(res, open(out, "w"), indent=1); print(json.dumps(res, indent=1))
PY
echo "hash total s: $(( $(date +%s)-T1 ))"
T2=$(date +%s)
cd $H
venv/bin/python severson_pipeline_v2.py "$RAW/2017-05-12.mat" "$RAW/2017-06-30.mat" "$RAW/2018-04-12.mat" "$OUT" "$OUT/file_sha256.json"
rc=$?
echo "pipeline rc=$rc, pipeline s: $(( $(date +%s)-T2 ))"
echo "total s: $(( $(date +%s)-T0 ))"
exit $rc
