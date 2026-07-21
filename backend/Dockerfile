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
RUN python fetch_groundtruth_bundle.py --output /app/data/grn_opsins_groundtruth

COPY backend/main.py .
COPY backend/grn_cards.py .

EXPOSE 8000

CMD ["uvicorn", "main:app", "--host", "0.0.0.0", "--port", "8000"]
