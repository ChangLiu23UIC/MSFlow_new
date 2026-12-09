FROM python:3.13-slim

COPY --from=ghcr.io/astral-sh/uv:latest /uv /uvx /bin/

# MinerU's OCR stack uses opencv, which needs libGL and glib even when headless.
RUN apt-get update \
    && apt-get install -y --no-install-recommends libgl1 libglib2.0-0 \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# The spec engine ships as a vendored wheel: a path source pointing outside the build
# context cannot be resolved here. Rebuild it with scripts/vendor-spec.sh.
COPY pyproject.toml uv.lock ./
COPY vendor ./vendor
RUN uv sync --frozen --no-dev

# MinerU lives in a SEPARATE venv, deliberately. Its transformers pin requires
# huggingface-hub <1.0, while pydantic-ai 1.x in /app/.venv requires >=1.3.4 — the two
# cannot share an environment. The backend never imports MinerU; it shells out to this
# CLI via MSFLOW_MINERU_CMD.
#
# torch comes from the PyTorch CPU index: the default PyPI wheel bundles CUDA libraries
# worth several gigabytes that the `pipeline` backend never uses.
RUN uv venv /opt/mineru \
    && VIRTUAL_ENV=/opt/mineru uv pip install --no-cache \
        --index-url https://download.pytorch.org/whl/cpu torch torchvision

# `six` is an UNDECLARED dependency of MinerU 3.4.5: its bundled pytorchocr imports it
# (mineru/model/utils/pytorchocr/data/imaug/operators.py) but nothing requires it, so
# extraction only works where something else happened to install it. A clean install
# fails at OCR time with ModuleNotFoundError: No module named 'six'.
RUN VIRTUAL_ENV=/opt/mineru uv pip install --no-cache "mineru[pipeline]>=3.4,<4" six

# HF_HOME: model weights (~1-2 GB) download on first use. Mount a volume there, or every
# container restart re-downloads them.
# MSFLOW_PDF_CACHE: extraction output keyed by file hash — re-parsing the same paper is
# free, but only if this survives the container.
ENV MSFLOW_MINERU_CMD=/opt/mineru/bin/mineru \
    HF_HOME=/models \
    MSFLOW_PDF_CACHE=/pdf-cache

COPY . .

EXPOSE 8000

CMD ["uv", "run", "uvicorn", "main:app", "--host", "0.0.0.0", "--port", "8000"]
