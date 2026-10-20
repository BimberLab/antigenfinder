#!/bin/bash
# Download HLAthena models into $HLATHENA_MODELS_DIR
# Usage: prefetch.sh [ALLELE ...]
# With no alleles, only the shared pan-allele network is fetched.
# Each allele adds roughly 60 MB for an allele-specific network
set -euo pipefail

ROOT="${HLATHENA_MODELS_DIR:-/opt/hlathena-models}"
GSUTIL=/opt/hlathena/bin/gsutil
BUCKET=gs://msmodels/
LENS="8 9 10 11"

mkdir -p "${ROOT}/models/models_linear" "${ROOT}/models/ecdf" "${ROOT}/models_panpan/models_linear_pan_pan" "${ROOT}/models_panpan/ecdf"

${GSUTIL} -m cp -r ${BUCKET}models_panpan/models_pan_pan_CV/ "${ROOT}/models_panpan/"

for raw in "$@"; do
    allele=$(echo "${raw}" | sed -e 's/HLA-//' -e 's/\*//' -e 's/://g')
    hla=$(echo "${allele}" | cut -c1)
    echo "Prefetching ${allele}"
    for len in ${LENS}; do
        use_specific=$(grep -w "${allele}" /data/model_exists_dat.txt | grep -w "${len}" | cut -d ' ' -f 3 || true)
        if [ "${use_specific}" == "1" ]; then
            if [ ! -d "${ROOT}/models/${allele}" ]; then
                ${GSUTIL} cp ${BUCKET}${allele}.tar.gz "${ROOT}/models/"
                tar -xzf "${ROOT}/models/${allele}.tar.gz" -C "${ROOT}/models"
            fi
            ${GSUTIL} cp ${BUCKET}models_linear/models_linear_${len}_${allele}_slim.RDS "${ROOT}/models/models_linear/"
            ${GSUTIL} cp ${BUCKET}ecdf/ecdf_panpan_${allele}_nmhc_mhcflurry.RDS "${ROOT}/models/ecdf/"
        fi
        ${GSUTIL} cp ${BUCKET}models_panpan/models_linear_pan_pan/models_linear_${len}_${hla}_slim.RDS "${ROOT}/models_panpan/models_linear_pan_pan/"
        ${GSUTIL} cp ${BUCKET}models_panpan/ecdf/ecdf_panpan_${allele}.RDS "${ROOT}/models_panpan/ecdf/"
    done
done

du -sh "${ROOT}"
