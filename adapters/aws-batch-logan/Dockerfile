# Logan stream-scan worker for AWS Batch on Fargate. Build from the repository root:
#   docker build -f adapters/aws-batch-logan/Dockerfile -t allelic-logan .
FROM python:3.12-slim AS build
RUN apt-get update && apt-get install -y --no-install-recommends g++ && rm -rf /var/lib/apt/lists/*
COPY allelic_detection/assets/scan_unitigs.cpp /src/
RUN g++ -std=c++17 -O3 -static-libstdc++ -static-libgcc /src/scan_unitigs.cpp -o /scan_unitigs

FROM python:3.12-slim
RUN apt-get update && apt-get install -y --no-install-recommends zstd && rm -rf /var/lib/apt/lists/*
COPY --from=build /scan_unitigs /usr/local/bin/scan_unitigs
COPY pyproject.toml /app/
COPY allelic_detection /app/allelic_detection
RUN pip install --no-cache-dir /app boto3
COPY adapters/aws-batch-logan/task.py /usr/local/bin/logan-task
RUN useradd --create-home worker
USER worker
ENTRYPOINT ["python", "/usr/local/bin/logan-task"]
