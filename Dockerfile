# syntax=docker/dockerfile:1.7
#
# One image with antigenfinder plus MHCflurry and HLAthena, and optionally netMHCpan.
#
#   Public build:     docker build --platform linux/amd64 --target public -t antigenfinder .
#   With netMHCpan:   put your licensed netMHCpan-*.tar.gz in vendor/, then omit --target public.
#
# HLAthena only exists as a 2020 amd64 image (Debian 9, Python 3.6, R 3.3, Keras), so it is the base.
# antigenfinder and MHCflurry get their own Python 3.12 venv alongside it.

ARG HLATHENA_IMAGE=ssarkizova/hlathena-external@sha256:e4d9017705271f67d6b555d6cc5e04f952fd13ec3cb7aea5e88434f5de52fca6
ARG IMAGE_VARIANT=public
FROM ghcr.io/astral-sh/uv:0.8 AS uv
FROM ${HLATHENA_IMAGE} AS public

# Debian 9 is EOL, so in order to avoid a security warning, copy the current Debian keyring and check its signatures.
ADD --checksum=sha256:f699e2f88dca05212f2a452b58475f2993cb6993dfbafb1d0205a3291eb8b4b8 \
    https://deb.debian.org/debian/pool/main/d/debian-archive-keyring/debian-archive-keyring_2023.3+deb12u2_all.deb /tmp/keyring.deb
RUN dpkg-deb -x /tmp/keyring.deb /tmp/keyring \
    && cp /tmp/keyring/etc/apt/trusted.gpg.d/*.asc /etc/apt/trusted.gpg.d/ \
    && rm -rf /tmp/keyring /tmp/keyring.deb /etc/apt/sources.list.d/* \
    && printf 'deb http://archive.debian.org/debian stretch main\n' > /etc/apt/sources.list \
    && apt-get -o Acquire::Check-Valid-Until=false update \
    && apt-get install -y --no-install-recommends tcsh gawk rsync curl ca-certificates samtools \
    && rm -rf /var/lib/apt/lists/*

# HLAthena: patch model paths, replace revoked gsutil credentials, prefetch shared models
COPY docker/hlathena/ /opt/antigenfinder-docker/hlathena/
ENV HLATHENA_MODELS_DIR=/opt/hlathena-models \
    THEANO_FLAGS=base_compiledir=/tmp/.theano
ARG HLATHENA_PREFETCH_ALLELES=""
RUN bash /opt/antigenfinder-docker/hlathena/patch_hlathena.sh \
    && ln -s /opt/hlathena/predict.bash /usr/local/bin/hlathena-predict \
    && bash /opt/antigenfinder-docker/hlathena/prefetch.sh ${HLATHENA_PREFETCH_ALLELES} \
    && chmod -R a+rwX ${HLATHENA_MODELS_DIR}

# antigenfinder + MHCflurry in a separate Python 3.12
COPY --from=uv /uv /usr/local/bin/uv
ENV UV_PYTHON_INSTALL_DIR=/opt/uv-python \
    UV_NO_CACHE=1 \
    VIRTUAL_ENV=/opt/antigenfinder \
    MHCFLURRY_DATA_DIR=/opt/mhcflurry-data

# Debian 9 has glibc 2.24. Current numpy/pandas/torch wheels need 2.28
RUN uv python install 3.12 \
    && uv venv -p 3.12 ${VIRTUAL_ENV} \
    && uv pip install --index-url https://download.pytorch.org/whl/cpu "torch>=2.0,<2.6" \
    && uv pip install --no-build mhcflurry \
    && ${VIRTUAL_ENV}/bin/mhcflurry-downloads fetch models_class1_presentation \
    && chmod -R a+rX ${MHCFLURRY_DATA_DIR}

COPY requirements.txt /src/antigenfinder/
RUN uv pip install --no-build -r /src/antigenfinder/requirements.txt
COPY setup.py README.md /src/antigenfinder/
COPY antigenfinder/ /src/antigenfinder/antigenfinder/
RUN uv pip install --no-deps /src/antigenfinder

ENV PATH=/opt/antigenfinder/bin:${PATH}
ENTRYPOINT ["/usr/bin/tini", "--", "/opt/antigenfinder/bin/python", "-m", "antigenfinder"]

# Preload the full allele-specific catalog for GitHub releases.
FROM public AS release
RUN bash /opt/antigenfinder-docker/hlathena/prefetch.sh --loci A
RUN bash /opt/antigenfinder-docker/hlathena/prefetch.sh --loci B
RUN bash /opt/antigenfinder-docker/hlathena/prefetch.sh --loci CG
RUN awk 'NR > 1 {print $1}' /data/model_exists_dat.txt | sort -u | while read -r allele; do \
        test -f "${HLATHENA_MODELS_DIR}/models/${allele}.prefetched" \
            || { echo "Missing HLAthena model: ${allele}" >&2; exit 1; }; \
    done

# CI builds this target with the test stage cache disabled. Bind mounts keep
# fixtures out of the image, and no network means missing models fail the build.
FROM ${IMAGE_VARIANT} AS tested
RUN --network=none --mount=type=bind,source=test,target=/work/test \
    --mount=type=tmpfs,target=/tmp \
    cd /work && command -v mhcflurry-predict && command -v hlathena-predict \
    && ! command -v netMHCpan && test ! -e /opt/netMHCpan \
    && python -B -m unittest -v test/test_predictors_integration.py test/test_epitope_prediction.py

# Only local builds can install a licensed archive from vendor/.
FROM public AS local
COPY docker/install_netmhcpan.sh /opt/antigenfinder-docker/
RUN --mount=type=bind,source=vendor,target=/vendor \
    bash /opt/antigenfinder-docker/install_netmhcpan.sh /vendor
