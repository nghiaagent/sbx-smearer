# Builds sbx-smearer from a pinned commit on GitHub, so the image does not
# depend on the build context. Wave builds this file with an empty context.
FROM rust:1-bookworm AS builder

ARG SBX_SMEARER_REPO=https://github.com/nghiaagent/sbx-smearer
# The Wave CLI has no --build-arg flag, so the pin lives here. It is the commit
# on main with the 0.1.0 source, not the release commit, because a commit can't
# hold its own SHA. Bump it when the tool changes; override with --build-arg.
ARG SBX_SMEARER_REF=95862fd817c9a3412dca5e9a3c783d10eeeef51f

WORKDIR /src
# Fetch by SHA: `git clone --branch` cannot take one.
RUN test -n "${SBX_SMEARER_REF}" \
    || { echo "SBX_SMEARER_REF is empty: pass a pushed commit SHA" >&2; exit 1; } \
    && git init . \
    && git remote add origin "${SBX_SMEARER_REPO}" \
    && git fetch --depth 1 origin "${SBX_SMEARER_REF}" \
    && git checkout FETCH_HEAD \
    && cargo build --release --locked

FROM debian:bookworm-slim

ARG SBX_SMEARER_REPO=https://github.com/nghiaagent/sbx-smearer
ARG SBX_SMEARER_REF=95862fd817c9a3412dca5e9a3c783d10eeeef51f

LABEL org.opencontainers.image.source="${SBX_SMEARER_REPO}" \
      org.opencontainers.image.revision="${SBX_SMEARER_REF}" \
      org.opencontainers.image.licenses="MIT"

# Nextflow runs task scripts with bash and reads process stats with ps.
RUN apt-get update \
    && apt-get install -y --no-install-recommends bash procps \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /src/target/release/sbx-smearer /usr/local/bin/sbx-smearer
