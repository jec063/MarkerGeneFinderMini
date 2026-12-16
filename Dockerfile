FROM python:3.12-slim
WORKDIR /service
COPY requirements-api.txt .
RUN --mount=type=secret,id=pip_ca \
    if [ -f /run/secrets/pip_ca ]; then export PIP_CERT=/run/secrets/pip_ca; fi; \
    pip install --no-cache-dir -r requirements-api.txt && mkdir /library && chown 10001:10001 /library
# Only the project service modules are in the build context.
COPY --chmod=644 marker_gene_finder/*.py ./marker_gene_finder/
RUN chmod 755 ./marker_gene_finder
USER 10001:10001
ENV CELLCOPILOT_LIBRARY=/library PYTHONDONTWRITEBYTECODE=1
EXPOSE 8000
CMD ["uvicorn", "marker_gene_finder.project_api:create_app", "--factory", "--host", "0.0.0.0", "--port", "8000"]
