# Chloë (Small lab, UWA; MIT), version 0.1.18 from Zenodo
# (10.5281/zenodo.18194040), patched for nf-plastnupt (D05). See
# containers/README.md.
#
# Manifest.toml fixes every Julia dependency; the reference set
# (chloe_references v1.0.1) is an artifact pinned by Chloë's own
# Artifacts.toml, downloaded at build time: the image runs offline.
FROM julia:1.10.14-bookworm@sha256:40a62c74bc6500c0bb9e93a5dcbfbedeae89ede3d74a9d7bec72b2964e6bce0e

ARG CHLOE_URL="https://zenodo.org/records/18194040/files/Chloe.jl-master.zip?download=1"
ARG CHLOE_SHA256=134c6d3584b88db5a653003eccfd3242afe574083c0023708f97835c66747a63

# Package images are compiled for several CPU families, so that a host
# CPU other than the build machine's needs no recompilation.
ENV JULIA_CPU_TARGET="generic;sandybridge,-xsaveopt,clone_all;haswell,-rdrnd,base(1);x86-64-v4,-rdrnd,base(1)"

COPY chloe.patch Manifest.toml /tmp/

# unzip and patch are build tools only: their output is checked by the
# archive checksum and by the patch applying exactly.
RUN apt-get update \
    && apt-get install -y --no-install-recommends unzip patch \
    && julia -e "using Downloads; Downloads.download(\"${CHLOE_URL}\", \"/tmp/chloe.zip\")" \
    && echo "${CHLOE_SHA256}  /tmp/chloe.zip" | sha256sum -c - \
    && unzip -q /tmp/chloe.zip -d /opt \
    && mv /opt/Chloe.jl-master /opt/chloe \
    && cd /opt/chloe \
    && patch -p1 < /tmp/chloe.patch \
    && cp /tmp/Manifest.toml /opt/chloe/Manifest.toml \
    && JULIA_DEPOT_PATH=/opt/julia-depot julia --project=/opt/chloe -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()' \
    && chmod -R a+rX /opt/chloe /opt/julia-depot \
    && apt-get purge -y unzip patch \
    && rm -rf /var/lib/apt/lists/* /tmp/chloe.zip /tmp/chloe.patch /tmp/Manifest.toml

# The first depot is writable (Nextflow runs the container as the host
# user); the second holds the packages, artifacts and compiled caches.
ENV JULIA_DEPOT_PATH="/tmp/julia-depot:/opt/julia-depot"

RUN printf '#!/bin/sh\nexec julia --project=/opt/chloe /opt/chloe/chloe.jl "$@"\n' > /usr/local/bin/chloe \
    && chmod 755 /usr/local/bin/chloe

LABEL org.opencontainers.image.title="chloe" \
      org.opencontainers.image.description="Chloë 0.1.18 (Zenodo 10.5281/zenodo.18194040) with nf-plastnupt's determinism patch, Julia 1.10.14" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.source="https://github.com/frederic-mahe/nf-plastnupt"
