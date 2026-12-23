#!/usr/bin/env bash
# Koina on a machine without a GPU: clone, fetch weights, patch to CPU, build, start.
# usage: setup_cpu.sh WORKDIR ["Prosit_2020_intensity_HCD,ms2pip_HCD2021,..."]   needs: docker, uv, git
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); work=$1; pattern=${2:-Prosit_2020_intensity_HCD,Prosit_2019_irt,ms2pip_HCD2021,AlphaPept_ms2_generic}
mkdir -p "$work"; cd "$work"; work=$PWD
[ -d koina ] || { git clone -q https://github.com/broadinstitute/koina.git; git -C koina checkout -q a2db6c8 2>/dev/null || echo "note: pinned commit not found, using HEAD"; }
M=$work/koina/models
if [ ! -f .patched ]; then
  uv run -q --no-project --python 3.11 --with requests python -I "$here/prefetch_weights.py" "$M" | tee weights.log
  ! grep -q ^FAIL weights.log
  # 1. every non-ensemble model on CPU, one instance each (defaults assume a GPU server's memory)
  find "$M" -name config.pbtxt | while read -r f; do
    sed -i -E 's/KIND_GPU/KIND_CPU/; s/count: *[0-9]+/count: 1/' "$f"
    grep -qE 'ensemble|instance_group' "$f" || printf '\ninstance_group [ { count: 1 kind: KIND_CPU } ]\n' >> "$f"
  done
  # 2. Prosit 2019/2020 use the GPU-only CudnnRNN op: rewrite to CPU GRU, same weights
  mkdir -p original
  for m in Prosit_2019_intensity Prosit_2019_irt Prosit_2019_irt_supplement Prosit_2020_intensity_CID Prosit_2020_intensity_HCD Prosit_2020_intensity_TMT Prosit_2020_irt_TMT; do
    d=$M/Prosit/${m}_core/1/model.savedmodel; [ -d "original/$m" ] || mv "$d" "original/$m"; rm -rf "$d"; echo "$work/original/$m $d"
  done | xargs -P2 -L1 uv run -q --no-project --python 3.11 --with tensorflow-cpu==2.15.1 python "$here/cudnn2cpu.py" 2>convert.log
  # 3. TorchScript files with cuda:0 baked in
  for m in MultiFrag/multifrag25 AlphaPept/AlphaPept_ms2_generic_core UniSpec/unispec23; do
    uv run -q --no-project --python 3.11 python -I "$here/ts2cpu.py" "$M/$m/1/model.pt" "original/$(basename $m).pt"
  done
  c=$M/AlphaPept/AlphaPept_ms2_generic_core; sed -i "s/4cd4f26203898264db9e90f1fab309ce/$(md5sum "$c/1/model.pt" | cut -d' ' -f1)/" "$c/config.pbtxt"
  touch .patched
fi
# 4. numpy pinned: the upstream Dockerfile lets pip pull 1.26, which breaks MultiFrag's np.stack(generator)
mkdir -p image; : > image/ca.crt; [ -z "${SSL_CERT_FILE:-}" ] || cp "$SSL_CERT_FILE" image/ca.crt
cat > image/Dockerfile <<'D'
FROM nvcr.io/nvidia/tritonserver:23.05-py3
COPY ca.crt /tmp/ca.crt
RUN if [ -s /tmp/ca.crt ]; then export PIP_CERT=/tmp/ca.crt; fi; pip install --no-cache-dir numpy==1.24.3 requests ms2pip==3.13 psm-utils pandas pyteomics==4.6.2 rdkit==2024.3.5
D
docker build -q --network host ${HTTPS_PROXY:+--build-arg HTTPS_PROXY=$HTTPS_PROXY} -t koina-cpu:local image
docker rm -f koina-cpu >/dev/null 2>&1 || true
docker run -d --name koina-cpu --shm-size 8G -p 127.0.0.1:8500-8502:8500-8502 -e MODEL_PATTERN="$pattern" -v "$M:/models" koina-cpu:local /models/start.py >/dev/null
for i in $(seq 120); do curl -sf localhost:8501/v2/health/ready && { echo "koina ready after ${i}s: http://localhost:8501  grpc localhost:8500"; exit 0; }; sleep 1; done
docker logs --tail 40 koina-cpu; exit 1
