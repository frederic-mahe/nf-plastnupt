# PGA (Plastid Genome Annotator; Qu et al. 2019, GPL-3.0), patched for
# nf-plastnupt (D05). See containers/README.md.
#
# The base image is the bioconda BLAST+ build, pinned by digest; it ships
# perl, wget, tar and patch.
FROM quay.io/biocontainers/blast:2.17.0--hb02a186_1@sha256:39337662941c833833009a4f024d82d7ffc8b6e68fdb5a099f2f31672aeed2ea

ARG PGA_COMMIT=0683a0ec2b2061c49c60ec6c5a2293cd08623253
ARG PGA_SHA256=0d55b70e53de5d677522cb8fed646898c2ea28bc3f56275a919012f8bfd65c3c

COPY pga.patch /tmp/pga.patch

# The upstream script is checked before it is patched: a GitHub archive
# is not byte-stable, the file inside it is.
RUN wget -q -O /tmp/pga.tar.gz "https://github.com/quxiaojian/PGA/archive/${PGA_COMMIT}.tar.gz" \
    && mkdir -p /opt \
    && tar -xzf /tmp/pga.tar.gz -C /opt \
    && mv "/opt/PGA-${PGA_COMMIT}" /opt/pga \
    && echo "${PGA_SHA256}  /opt/pga/PGA.pl" | sha256sum -c - \
    && cd /opt/pga \
    && patch -p1 < /tmp/pga.patch \
    && rm -f /tmp/pga.tar.gz /tmp/pga.patch \
    && chmod -R a+rX /opt/pga

LABEL org.opencontainers.image.title="pga" \
      org.opencontainers.image.description="PGA (quxiaojian/PGA at 0683a0e) with nf-plastnupt's determinism and error patch, on BLAST+ 2.17.0" \
      org.opencontainers.image.licenses="GPL-3.0" \
      org.opencontainers.image.source="https://github.com/frederic-mahe/nf-plastnupt"
