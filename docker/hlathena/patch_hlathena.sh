#!/bin/bash
# Build-time patch for ssarkizova/hlathena-external.
# Writes /opt/hlathena/predict.bash, a copy of /pred/predict_docker.bash that:
#   - reads/writes models under $HLATHENA_MODELS_DIR 
#   - resolves gsutil to a shim that skips credentials
#   - Manages old Keras backends that can cause crashes
set -euo pipefail

SRC=/pred/predict_docker.bash
DEST_DIR=/opt/hlathena
DEST=${DEST_DIR}/predict.bash

mkdir -p ${DEST_DIR}/bin
install -m 755 "$(dirname "$0")/gsutil" ${DEST_DIR}/bin/gsutil

# Only skip extraction for complete, preloaded alleles. Runtime downloads still
# need the launcher's per-length handling for alleles outside the image.
sed \
    -e 's|\[ ! -f ${models_dir}/${models_path}${allele}.tar.gz \]|[ ! -f "${models_dir}/${allele}.prefetched" ]|' \
    -e "s#^models_dir='/models/'#hlathena_models_root=\"\${HLATHENA_MODELS_DIR:-/opt/hlathena-models}\"\nmodels_dir=\"\${hlathena_models_root}/models/\"#" \
    -e "s#^models_linear_dir='/models/models_linear/'#models_linear_dir=\"\${models_dir}models_linear/\"#" \
    -e "s#^models_ecdf_dir='/models/ecdf/'#models_ecdf_dir=\"\${models_dir}ecdf/\"#" \
    -e "s#^panmodels_dir='/models_panpan/'#panmodels_dir=\"\${hlathena_models_root}/models_panpan/\"#" \
    -e "s#^panmodels_linear_dir='/models_panpan/models_linear_pan_pan/'#panmodels_linear_dir=\"\${panmodels_dir}models_linear_pan_pan/\"#" \
    -e "s#^panmodels_ecdf_dir='/models_panpan/ecdf/'#panmodels_ecdf_dir=\"\${panmodels_dir}ecdf/\"\nmkdir -p \"\${models_linear_dir}\" \"\${models_ecdf_dir}\" \"\${panmodels_linear_dir}\" \"\${panmodels_ecdf_dir}\"#" \
    -e "s#^\( *\)python /#\1/opt/conda/envs/env/bin/python /#" \
    -e "s#^set -o errexit#export PATH=${DEST_DIR}/bin:/opt/conda/envs/env/bin:\$PATH\nexport HLATHENA_MODELS_DIR=\"\${HLATHENA_MODELS_DIR:-/opt/hlathena-models}\"\n\# TF 1.11 in this image needs AVX; fall back to Keras' Theano backend on CPUs without it (e.g. emulated amd64 on Apple Silicon)\nif ! grep -qw avx /proc/cpuinfo 2>/dev/null; then export KERAS_BACKEND=\"\${KERAS_BACKEND:-theano}\"; fi\nset -o errexit#" \
    ${SRC} > ${DEST}

# The python predictor hard-codes the model roots as well:
PRED_PY=/predict/mspredict/ann_pred_py3_specific_panpan.py
sed -i \
    -e "s#^model_path_specific = '/models/'#model_path_specific = os.environ.get('HLATHENA_MODELS_DIR', '/opt/hlathena-models') + '/models/'#" \
    -e "s#^model_path_panpan = '/models_panpan/'#model_path_panpan = os.environ.get('HLATHENA_MODELS_DIR', '/opt/hlathena-models') + '/models_panpan/'#" \
    ${PRED_PY}
if grep -qE "^model_path_(specific|panpan) = '/models" ${PRED_PY}; then
    echo "patch_hlathena.sh: failed to patch model paths in ${PRED_PY}" >&2
    exit 1
fi

chmod 755 ${DEST}

# Fail the build if upstream changed in a way that breaks our patch
for pattern in '${allele}.prefetched' "hlathena_models_root=" "panmodels_ecdf_dir=\"\${panmodels_dir}ecdf/\"" "${DEST_DIR}/bin:" "/opt/conda/envs/env/bin/python /predict"; do
    if ! grep -qF "${pattern}" ${DEST}; then
        echo "patch_hlathena.sh: expected pattern not found after patching: ${pattern}" >&2
        exit 1
    fi
done
if grep -qE "'/models(_panpan)?/" ${DEST}; then
    echo "patch_hlathena.sh: hard-coded /models path remains" >&2
    exit 1
fi

echo "Wrote ${DEST}"
