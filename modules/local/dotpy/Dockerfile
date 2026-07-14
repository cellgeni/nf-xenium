FROM nvidia/cuda:12.1.1-cudnn8-runtime-ubuntu22.04

LABEL maintainer="yc6@sanger.ac.uk"

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

# ── 1. System packages ────────────────────────────────────────────────────────
RUN apt-get update && apt-get install -y --no-install-recommends \
        software-properties-common \
        curl \
        git \
        build-essential \
        libgomp1 \
    && add-apt-repository ppa:deadsnakes/ppa \
    && apt-get update && apt-get install -y --no-install-recommends \
        python3.10 \
        python3.10-dev \
        python3.10-distutils \
    && curl -sS https://bootstrap.pypa.io/get-pip.py | python3.10 \
    && update-alternatives --install /usr/bin/python python /usr/bin/python3.10 1 \
    && update-alternatives --install /usr/bin/python3 python3 /usr/bin/python3.10 1 \
    && pip install --no-cache-dir --upgrade pip setuptools wheel \
    && apt-get clean && rm -rf /var/lib/apt/lists/*

# ── 2. PyTorch (CUDA 12.1) ────────────────────────────────────────────────────
RUN pip install --no-cache-dir \
        "torch==2.3.1+cu121" \
        --index-url https://download.pytorch.org/whl/cu121

# ── 3. DOTpy runtime dependencies ────────────────────────────────────────────
RUN pip install --no-cache-dir \
        numpy>=1.20.0 \
        scanpy>=1.9.0 \
        anndata>=0.8.0 \
        matplotlib>=3.5.0 \
        scikit-learn>=1.0.0 \
        scipy>=1.7.0 \
        squidpy \
        pandas \
        natsort

# ── 4. DOTpy ──────────────────────────────────────────────────────────────────
RUN git clone --depth 1 https://github.com/earmingol/DOTpy.git /opt/DOTpy \
    && pip install --no-cache-dir /opt/DOTpy

# ── 5. JupyterLab + papermill ─────────────────────────────────────────────────
RUN pip install --no-cache-dir \
        "jupyterlab==4.2.5" \
        "papermill==2.6.0"


# ── 6. Dockerfile provenance ──────────────────────────────────────────────────
COPY Dockerfile /docker/
RUN chmod -R 755 /docker
