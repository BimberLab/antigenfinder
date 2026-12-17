#!/bin/bash
# Script for running HLAthena from the antigenfinder image using an installaction of antigenfinder located outside the container.
#   export ANTIGENFINDER_HLATHENA=/path/to/hlathena-wrapper.sh
#
# Environment:
#   ANTIGENFINDER_IMAGE       image to use (default ghcr.io/bimberlab/antigenfinder:latest)
#   ANTIGENFINDER_RUNTIME     docker | apptainer | singularity
#   ANTIGENFINDER_SIF         for apptainer/singularity, a local .sif instead of pulling from the registry
#   HLATHENA_MODELS_DIR       
#
set -euo pipefail

IMAGE=${ANTIGENFINDER_IMAGE:-ghcr.io/bimberlab/antigenfinder:latest}
MODELS=${HLATHENA_MODELS_DIR:-${HOME}/.cache/hlathena-models}
mkdir -p "${MODELS}"

rundir=""
args=("$@")
for ((i = 0; i < ${#args[@]}; i++)); do
    if [ "${args[$i]}" == "--rundir" ] || [ "${args[$i]}" == "-r" ]; then
        rundir=${args[$((i + 1))]}
    fi
done
if [ -z "${rundir}" ]; then
    echo "hlathena-wrapper: --rundir is required" >&2
    exit 1
fi
mkdir -p "${rundir}"
rundir=$(cd "${rundir}" && pwd)

runtime=${ANTIGENFINDER_RUNTIME:-}
if [ -z "${runtime}" ]; then
    for r in docker apptainer singularity; do
        if command -v ${r} > /dev/null; then runtime=${r}; break; fi
    done
fi

case "${runtime}" in
    docker)
        exec docker run --rm --platform linux/amd64 \
            -u "$(id -u):$(id -g)" -e HOME=/tmp \
            -v "${rundir}:${rundir}" -v "${MODELS}:/opt/hlathena-models" \
            --entrypoint /opt/hlathena/predict.bash "${IMAGE}" "$@"
        ;;
    apptainer|singularity)
        exec ${runtime} exec --cleanenv \
            -B "${rundir}:${rundir}" -B "${MODELS}:/opt/hlathena-models" \
            "${ANTIGENFINDER_SIF:-docker://${IMAGE}}" /opt/hlathena/predict.bash "$@"
        ;;
    *)
        echo "hlathena-wrapper: no container runtime found (docker, apptainer, singularity)" >&2
        exit 1
        ;;
esac
