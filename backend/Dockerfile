FROM python:3.11-slim

# Install MMseqs2. The single canonical Zenodo artifact is fetched below and
# validated against its immutable SHA-256 before it enters the image.
RUN apt-get update && \
    apt-get install -y --no-install-recommends git wget && \
    wget -qO /usr/local/bin/mmseqs https://mmseqs.com/latest/mmseqs-linux-avx2.tar.gz && \
    cd /tmp && tar xzf /usr/local/bin/mmseqs && \
    cp /tmp/mmseqs/bin/mmseqs /usr/local/bin/mmseqs && \
    chmod +x /usr/local/bin/mmseqs && \
    rm -rf /tmp/mmseqs /usr/local/bin/mmseqs*.tar.gz && \
    apt-get purge -y wget && apt-get autoremove -y && \
    rm -rf /var/lib/apt/lists/*

WORKDIR /app

# Install backend dependencies.
COPY backend/requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

# Use the checked-out core Protos package. The backend only needs its GRN and
# sequence-processing modules; cloning the remote repository recursively also
# attempts to fetch unrelated private model submodules.
COPY protos/src/protos ./protos
COPY backend/protos_minimal_init.py ./protos/__init__.py
COPY backend/protos_minimal_init.py ./protos/processing/__init__.py
COPY backend/protos_minimal_init.py ./protos/processing/grn/__init__.py
COPY backend/protos_minimal_init.py ./protos/processing/sequence/__init__.py
COPY backend/protos_minimal_init.py ./protos/io/__init__.py
COPY backend/protos_minimal_init.py ./protos/analysis/__init__.py

COPY backend/groundtruth_bundle.py .
COPY backend/fetch_groundtruth_bundle.py .

# Release builds pass a unique token so Docker re-fetches the pinned Zenodo
# artifact without invalidating the slower dependency-install layers above.
ARG ZENODO_REFRESH_TOKEN=local
ARG SOURCE_REV=unknown
LABEL org.opencontainers.image.revision="${SOURCE_REV}" \
      ch.psi.rhodo.zenodo-record="21473640"
RUN echo "Fetching Zenodo bundle for ${ZENODO_REFRESH_TOKEN}" && \
    python fetch_groundtruth_bundle.py --output /app/data/grn_opsins_groundtruth

COPY backend/main.py .
COPY backend/grn_cards.py .

EXPOSE 8000

HEALTHCHECK --interval=30s --timeout=5s --start-period=30s --retries=3 \
    CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8000/health', timeout=3).read()" || exit 1

CMD ["uvicorn", "main:app", "--host", "0.0.0.0", "--port", "8000"]
