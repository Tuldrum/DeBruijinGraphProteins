# syntax=docker/dockerfile:1

# python:3.12-slim-bookworm publishes one manifest for linux/amd64, linux/arm64
# and other architectures. biopython, numpy and pandas ship wheels for those
# platforms, so this image builds without a compiler.
FROM python:3.12-slim-bookworm

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_ROOT_USER_ACTION=ignore

WORKDIR /app

COPY requirements.txt .
RUN python -m pip install -r requirements.txt

COPY app ./app
COPY Proccesor.py .

ENTRYPOINT ["python", "Proccesor.py"]
