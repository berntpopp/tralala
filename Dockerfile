# syntax=docker/dockerfile:1
# Multi-stage glibc container for tralala (CRAM enabled), with /bin/sh intact and no ENTRYPOINT
# so Nextflow, Snakemake, and Apptainer can execute arbitrary shell commands inside it.
FROM rust:1.99.1-bookworm@sha256:e6f2cff35d0f309acf8433b4f05878ed77092602c5065cc81801177da0bb3a9c AS build
SHELL ["/bin/bash", "-o", "pipefail", "-c"]
WORKDIR /src
# rust-toolchain.toml is not copied: the image already pins Rust 1.99.1.
COPY Cargo.toml Cargo.lock ./
COPY .cargo .cargo
COPY crates crates
COPY scripts/release/third-party-licenses.py scripts/release/third-party-licenses.py
RUN cargo build --release --locked --features tralala-cli/cram --bin tralala \
    && strip /src/target/release/tralala \
    && python3 scripts/release/third-party-licenses.py "$(rustc -vV | sed -n 's/^host: //p')" /src/THIRD-PARTY-LICENSES.txt \
    && cp "$(rustc --print sysroot)/share/doc/rust/COPYRIGHT-library.html" /src/COPYRIGHT-rust-std.html

FROM debian:bookworm-slim@sha256:8fc23199a66929a35c183c2592c022cd5a99f07fd512fc0e1b9cee4b7329fe2c
COPY --from=build /src/target/release/tralala /usr/local/bin/tralala
COPY packs /usr/local/share/tralala/packs
COPY LICENSE LICENSE-DATA /usr/local/share/licenses/tralala/
COPY --from=build /src/THIRD-PARTY-LICENSES.txt /src/COPYRIGHT-rust-std.html /usr/local/share/licenses/tralala/
ENV TRALALA_PACKS=/usr/local/share/tralala/packs
USER 65532:65532
CMD ["tralala", "--help"]
