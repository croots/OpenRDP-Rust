# OpenRDP (Rust) container
#
# Build:
#   docker build -t openrdp .
# Run:
#   cat alignment.fasta | docker run -i --rm openrdp -c /app/cfg.ini > output.csv

FROM rust:1.98-slim AS builder
WORKDIR /app
COPY Cargo.toml Cargo.lock ./
COPY src ./src
COPY default.ini ./
RUN cargo build --release

FROM debian:bookworm-slim
RUN apt-get update \
    && apt-get install -y --no-install-recommends libstdc++6 \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /app/target/release/openrdp /usr/local/bin/openrdp

# Bundled third-party binaries. On a generic glibc distribution these run
# unmodified; the Rust wrapper finds them through the environment variables.
COPY reference/openrdp/bin/GENECONV/geneconv.Unix /opt/openrdp/bin/geneconv
COPY reference/openrdp/bin/3Seq/3seq.Unix /opt/openrdp/bin/3seq
COPY reference/openrdp/bin/3Seq/myPvalueTable /opt/openrdp/myPvalueTable
COPY docker/docker.cfg /app/cfg.ini

ENV OPENRDP_GENECONV_BIN=/opt/openrdp/bin/geneconv \
    OPENRDP_3SEQ_BIN=/opt/openrdp/bin/3seq \
    OPENRDP_3SEQ_TABLE=/opt/openrdp/myPvalueTable

ENTRYPOINT ["openrdp"]
