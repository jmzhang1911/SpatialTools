FROM python:3.11-slim

COPY --from=ghcr.io/astral-sh/uv:0.11.13 /uv /usr/local/bin/uv
ENV UV_PYTHON_DOWNLOADS=never UV_LINK_MODE=copy

WORKDIR /app
COPY pyproject.toml uv.lock .python-version README.md ./
RUN uv sync --locked --no-install-project

COPY spatial_tools/ spatial_tools/
RUN uv sync --locked --no-editable

EXPOSE 5070
CMD ["uv", "run", "--no-sync", "spatialtools-app", "--host", "0.0.0.0", "--port", "5070"]
