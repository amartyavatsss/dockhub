FROM python:3.11-slim-bookworm

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

WORKDIR /app

RUN apt-get update \
    && apt-get install -y --no-install-recommends autodock-vina openbabel \
    && rm -rf /var/lib/apt/lists/* \
    && command -v vina \
    && command -v obabel

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt \
    && command -v mk_prepare_receptor.py \
    && command -v mk_prepare_ligand.py \
    && mk_prepare_receptor.py --help >/dev/null \
    && mk_prepare_ligand.py --help >/dev/null

COPY gunicorn.conf.py ./gunicorn.conf.py
COPY DockHub/backend/app.py ./DockHub/backend/app.py
COPY DockHub/backend/vina_runner.py ./DockHub/backend/vina_runner.py
COPY DockHub/backend/templates ./DockHub/backend/templates
COPY DockHub/backend/static ./DockHub/backend/static

WORKDIR /app/DockHub/backend

EXPOSE 10000
CMD ["sh", "-c", "gunicorn --config /app/gunicorn.conf.py --bind 0.0.0.0:${PORT:-10000} app:app"]
