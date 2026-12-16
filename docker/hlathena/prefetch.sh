#!/bin/bash
# Download HLAthena models into $HLATHENA_MODELS_DIR
# Usage: prefetch.sh [ALLELE ...] | prefetch.sh --loci ABCG
# With no alleles, only the shared pan-allele network is fetched.
set -euo pipefail

ROOT="${HLATHENA_MODELS_DIR:-/opt/hlathena-models}"
GSUTIL=/opt/hlathena/bin/gsutil
BUCKET=gs://msmodels/
LENS="8 9 10 11"

if [[ ${1:-} == --loci ]]; then
    # Split the pinned model catalog across layers to stay below GHCR's layer limit.
    alleles=$(awk -v loci="$2" 'NR > 1 && index(loci, substr($1, 1, 1)) {print $1}' /data/model_exists_dat.txt | sort -u)
    [[ -n $alleles ]] || { echo "No HLAthena models for $2" >&2; exit 1; }
    mapfile -t catalog <<< "$alleles"
    set -- "${catalog[@]}"
fi

mkdir -p "${ROOT}/models/models_linear" "${ROOT}/models/ecdf" "${ROOT}/models_panpan/models_linear_pan_pan" "${ROOT}/models_panpan/ecdf"

${GSUTIL} -m cp -r ${BUCKET}models_panpan/models_pan_pan_CV/ "${ROOT}/models_panpan/"

for raw in "$@"; do
    allele=$(echo "${raw}" | sed -e 's/HLA-//' -e 's/\*//' -e 's/://g')
    hla=$(echo "${allele}" | cut -c1)
    if [[ -f "${ROOT}/models/${allele}.prefetched" ]]; then
        continue
    fi
    echo "Prefetching ${allele}"
    for len in ${LENS}; do
        use_specific=$(grep -w "${allele}" /data/model_exists_dat.txt | grep -w "${len}" | cut -d ' ' -f 3 || true)
        if [ "${use_specific}" == "1" ]; then
            if [ ! -d "${ROOT}/models/${allele}" ]; then
                ${GSUTIL} cp ${BUCKET}${allele}.tar.gz "${ROOT}/models/"
                tar --no-same-owner -xzf "${ROOT}/models/${allele}.tar.gz" -C "${ROOT}/models"
                chmod -R a+rX "${ROOT}/models/${allele}"
                rm "${ROOT}/models/${allele}.tar.gz"
            fi
            ${GSUTIL} cp ${BUCKET}models_linear/models_linear_${len}_${allele}_slim.RDS "${ROOT}/models/models_linear/"
            if [[ ! -s "${ROOT}/models/ecdf/ecdf_panpan_${allele}_nmhc_mhcflurry.RDS" ]]; then
                ${GSUTIL} cp ${BUCKET}ecdf/ecdf_panpan_${allele}_nmhc_mhcflurry.RDS "${ROOT}/models/ecdf/"
            fi
        fi
        linear=models_linear_${len}_${hla}_slim.RDS
        if [[ ! -s "${ROOT}/models_panpan/models_linear_pan_pan/${linear}" ]]; then
            ${GSUTIL} cp ${BUCKET}models_panpan/models_linear_pan_pan/${linear} "${ROOT}/models_panpan/models_linear_pan_pan/"
        fi
    done
    ${GSUTIL} cp ${BUCKET}models_panpan/ecdf/ecdf_panpan_${allele}.RDS "${ROOT}/models_panpan/ecdf/"
    touch "${ROOT}/models/${allele}.prefetched"
done

du -sh "${ROOT}"
