# Pinned to a specific minor release so a rebuild does not silently change
# the Python version under a pinned dependency set.
#
# Must be a glibc base. RDKit, Shapely and pandas publish manylinux_2_28
# wheels, which need glibc >= 2.28; Debian bookworm (this image) has 2.36.
# An Alpine/musl base has no matching wheels and would try to build RDKit
# from source, which fails.
FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    STREAMLIT_SERVER_PORT=8501 \
    STREAMLIT_SERVER_ADDRESS=0.0.0.0 \
    STREAMLIT_SERVER_HEADLESS=true \
    STREAMLIT_BROWSER_GATHER_USAGE_STATS=false \
    MPLBACKEND=Agg

# libxrender/libxext are needed by RDKit's drawing code; the rest keep the
# image minimal.
RUN apt-get update \
    && apt-get install -y --no-install-recommends libxrender1 libxext6 curl \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

COPY requirements.txt ./
RUN pip install --no-cache-dir -r requirements.txt

COPY boiled_egg ./boiled_egg
COPY frontend.py ./
COPY .streamlit ./.streamlit

# Run as a non-root user. Uploads are held in memory, so no writable data
# directory is needed.
RUN useradd --create-home --uid 10001 appuser && chown -R appuser:appuser /app
USER appuser

EXPOSE 8501

HEALTHCHECK --interval=30s --timeout=5s --start-period=20s --retries=3 \
    CMD curl --fail http://localhost:8501/_stcore/health || exit 1

CMD ["streamlit", "run", "frontend.py"]
