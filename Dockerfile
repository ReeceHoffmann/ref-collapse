# ── Stage 1: build CD-HIT ────────────────────────────────────────────────────
FROM debian:bookworm-slim AS cd-hit-builder

RUN apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates make g++ zlib1g-dev wget \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /build
RUN wget -q https://github.com/weizhongli/cdhit/releases/download/V4.8.1/cd-hit-v4.8.1-2019-0228.tar.gz \
    && tar -xzf cd-hit-v4.8.1-2019-0228.tar.gz

WORKDIR /build/cd-hit-v4.8.1-2019-0228
RUN make


# ── Stage 2: base (all bioinformatics tools) ─────────────────────────────────
FROM ghcr.io/astral-sh/uv:python3.13-bookworm-slim AS base

COPY --from=cd-hit-builder /build/cd-hit-v4.8.1-2019-0228/cd-hit* /usr/local/bin/

RUN apt-get update && apt-get install -y --no-install-recommends \
        art-nextgen-simulation-tools \
        bowtie2 \
        libgomp1 \
        samtools \
    && rm -rf /var/lib/apt/lists/*


# ── Stage 3: runtime ─────────────────────────────────────────────────────────
FROM base AS runtime

WORKDIR /app

ENV UV_COMPILE_BYTECODE=1
ENV UV_LINK_MODE=copy

RUN --mount=type=cache,target=/root/.cache/uv \
    --mount=type=bind,source=uv.lock,target=uv.lock \
    --mount=type=bind,source=pyproject.toml,target=pyproject.toml \
    uv sync --locked --no-install-project

COPY . /app
RUN --mount=type=cache,target=/root/.cache/uv \
    uv sync --locked

ENV PATH="/app/.venv/bin:$PATH"

WORKDIR /work

ENTRYPOINT ["ref-collapse"]


# ── Stage 4: test ─────────────────────────────────────────────────────────────
FROM runtime AS test

WORKDIR /app

RUN --mount=type=cache,target=/root/.cache/uv \
    --mount=type=bind,source=uv.lock,target=uv.lock \
    --mount=type=bind,source=pyproject.toml,target=pyproject.toml \
    uv sync --locked --group dev

ENTRYPOINT []
CMD ["pytest"]
