FROM rocker/r-ver:4.2.3
RUN apt-get update -qq && apt-get install -y --no-install-recommends r-cran-rcpp r-cran-mvtnorm r-cran-lhs r-cran-rcolorbrewer r-cran-mnormt r-cran-coda r-cran-mcmcpack r-cran-jsonlite python3-boto3 && rm -rf /var/lib/apt/lists/*
ENV R_LIBS_SITE=/usr/lib/R/site-library
ENV R_LIBS=/opt/mitus-library
WORKDIR /app
COPY . .
RUN /usr/bin/python3 research/structural_patch.py && mkdir -p /opt/mitus-library && sha256sum R/map_calib_states.R && mv R/map_calib_states.R /tmp/map_calib_states.R.excluded && R CMD INSTALL --no-multiarch --library=/opt/mitus-library .
CMD ["sh","-c","test -n \"$MITUS_S3_KEY\" && test -n \"$MITUS_S3_SECRET\" && test -n \"$MITUS_S3_ENDPOINT\" && test -d /data && /usr/bin/python3 research/sd_fetch.py && /usr/bin/python3 research/fetch_contemporary.py && Rscript research/matched_structural.R"]
