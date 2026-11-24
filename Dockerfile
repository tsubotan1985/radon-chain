FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    TZ=Asia/Tokyo

WORKDIR /app

COPY requirements.txt /app/requirements.txt
RUN pip install --no-cache-dir -r /app/requirements.txt

COPY app /app/app
COPY data /app/data
COPY static /app/static
COPY tests /app/tests

# Plotly.js を CDN ではなく site-packages から同梱する（完全オフライン動作）
RUN python -c "import os, shutil, plotly; \
    src = os.path.join(os.path.dirname(plotly.__file__), 'package_data', 'plotly.min.js'); \
    dst = os.path.join('static', 'plotly.min.js'); \
    shutil.copy(src, dst); \
    print('copied plotly.min.js', os.path.getsize(dst), 'bytes')"

RUN test -s static/plotly.min.js

EXPOSE 8096

HEALTHCHECK --interval=30s --timeout=5s --start-period=10s --retries=3 \
    CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8096/api/health', timeout=4)"

CMD ["uvicorn", "app.main:app", "--host", "0.0.0.0", "--port", "8096", "--workers", "1"]
