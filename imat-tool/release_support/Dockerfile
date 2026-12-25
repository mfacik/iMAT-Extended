# Build from the clean reviewed imat-tool source directory:
# docker build -f release_support/Dockerfile -t imat-extended:0.9.0-rc.1 .
# Scientific CLI only; no GUI listener exposed and no licensed solver bundled.
FROM python:3.10-slim
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 SYMPY_USE_CACHE=no IMAT_HOME=/results IMAT_FROZEN=1
WORKDIR /app
RUN apt-get update && apt-get install -y --no-install-recommends libglpk40 libgomp1 && rm -rf /var/lib/apt/lists/*
COPY requirements.txt constraints.txt /app/
RUN python -m pip install --no-cache-dir -r requirements.txt -c constraints.txt
COPY *.py /app/
COPY model/Human-GEM-1.12.0.xml /app/model/Human-GEM-1.12.0.xml
COPY gui/ /app/gui/
RUN python -c "from phase9_release import inventory; assert inventory()['model_verified']"
ENTRYPOINT ["python","/app/phase7_workflows.py"]
CMD ["--help"]
