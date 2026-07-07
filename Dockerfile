FROM condaforge/mambaforge:23.3.1-1

LABEL org.opencontainers.image.title="rnaseq-de-pipeline" \
      org.opencontainers.image.description="FastQC -> STAR -> featureCounts -> DESeq2 -> MultiQC environment"

COPY environment.yml /tmp/environment.yml

RUN mamba env create -f /tmp/environment.yml -n rnaseq-de && \
    mamba clean -afy

ENV PATH=/opt/conda/envs/rnaseq-de/bin:$PATH
SHELL ["/bin/bash", "-c"]

RUN echo "source activate rnaseq-de" >> ~/.bashrc

COPY bin/ /usr/local/bin/
RUN chmod +x /usr/local/bin/*.R

ENTRYPOINT ["/bin/bash", "-c"]
