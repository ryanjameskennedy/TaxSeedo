FROM python:3.12-slim AS build

WORKDIR /src
COPY pyproject.toml README.md LICENSE ./
COPY taxseedo ./taxseedo
RUN pip install --no-cache-dir build && python -m build --wheel --outdir /dist


FROM python:3.12-slim

RUN apt-get update \
    && apt-get install -y --no-install-recommends ncbi-blast+ \
    && rm -rf /var/lib/apt/lists/*

COPY --from=build /dist /dist
RUN pip install --no-cache-dir "$(ls /dist/*.whl)[predict]" && rm -rf /dist

ENV MPLBACKEND=Agg \
    MPLCONFIGDIR=/tmp/matplotlib \
    TAXSEEDO_DB=/db

RUN useradd --create-home taxseedo
USER taxseedo
WORKDIR /data

LABEL org.opencontainers.image.title="TaxSeedo" \
      org.opencontainers.image.description="Rapid classification of bacteria and fungi using taxon-unique gene-start seeds" \
      org.opencontainers.image.source="https://github.com/ryanjameskennedy/TaxSeedo" \
      org.opencontainers.image.licenses="GPL-3.0-or-later"

CMD ["taxseedo", "--help"]
