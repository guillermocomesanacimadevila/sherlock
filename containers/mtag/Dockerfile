FROM mambaorg/micromamba:1.5.10

# MTAG Dockerfile
ARG MTAG_COMMIT=9e17f3cf1fbcf57b6bc466daefdc51fd0de3c5dc

LABEL org.opencontainers.image.title="sherlock-mtag" \
      org.opencontainers.image.description="MTAG for nf-core/sherlock" \
      org.opencontainers.image.source="https://github.com/guillermocomesanacimadevila/sherlock" \
      org.opencontainers.image.licenses="GPL-3.0" \
      org.opencontainers.image.version="1.0.8-9e17f3c"
      
USER root

RUN micromamba install -y -n base -c conda-forge \
        procps-ng \
        git \
        gzip \
    && micromamba clean -a -y 

# sherlock env first: bin/sherlockMTAG.py runs on python3 + polars
# the mtag wrapper calls the mtag env's python by full path, so PATH order doesn't affect it
ENV PATH=/opt/conda/envs/sherlock/bin:/opt/conda/envs/mtag/bin:/opt/conda/bin:$PATH

# python 2.7 only; pandas < 1.0 because mtag.py uses .as_matrix()
# MTAG ships its own LDSC (ldsc_mod/), so no separate ldsc env
RUN micromamba create -y -n mtag -c conda-forge \
        python=2.7 \
        numpy=1.16 \
        pandas=0.24.2 \
        scipy=1.2 \
        bitarray \
        joblib \
    && micromamba clean -a -y

# python 3 + polars for bin/sherlockMTAG.py
RUN micromamba create -y -n sherlock -c conda-forge \
        python=3.12 \
        polars=1.43.0 \
    && micromamba clean -a -y

# clone mtag repo
RUN git clone https://github.com/JonJala/mtag.git /opt/mtag \
    && git -C /opt/mtag checkout ${MTAG_COMMIT} \
    && rm -rf /opt/mtag/.git /opt/mtag/ld_ref_panel

# wrapper so the module just calls `mtag`
RUN printf '#!/bin/bash\nexec /opt/conda/envs/mtag/bin/python /opt/mtag/mtag.py "$@"\n' > /usr/local/bin/mtag \
    && chmod +x /usr/local/bin/mtag

# verify
RUN mtag --help > /dev/null \
    && /opt/conda/envs/mtag/bin/python -c "import joblib, bitarray, pandas; pandas.DataFrame([[1]]).as_matrix()" \
    && python3 -c "import polars"