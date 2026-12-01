FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PYTHONPATH=/app

WORKDIR /app

RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    git \
    && rm -rf /var/lib/apt/lists/*

COPY requirements-core.txt pyproject.toml /app/
RUN pip install --no-cache-dir -r /app/requirements-core.txt

COPY backend /app/backend
COPY ml /app/ml
COPY docs/experiments /app/docs/experiments

RUN mkdir -p /app/artifacts/cache /app/artifacts/reports /app/artifacts/uploads

EXPOSE 8000

CMD ["uvicorn", "backend.app.main:app", "--host", "0.0.0.0", "--port", "8000"]
