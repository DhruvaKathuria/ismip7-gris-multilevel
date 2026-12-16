# rocker/r-ver pins CRAN to a dated snapshot for this R version, so package versions are reproducible.
FROM rocker/r-ver:4.5.1

RUN apt-get update \
    && apt-get install -y --no-install-recommends libnetcdf-dev \
    && rm -rf /var/lib/apt/lists/*

RUN Rscript -e "install.packages('ncdf4')" \
    && Rscript -e "library(ncdf4)"

ARG APP_HOME="/opt/ismip7-gris-multilevel"
WORKDIR ${APP_HOME}
COPY . .

RUN R CMD INSTALL --no-docs --no-multiarch . \
    && ln -s "$(Rscript -e "cat(system.file('bin', 'ismip7-gris-multilevel', package = 'ismip7grismultilevel'))")" \
       /usr/local/bin/ismip7-gris-multilevel

# Use custom user/group so container not run with root permissions.
USER 9876:9876

ENTRYPOINT ["ismip7-gris-multilevel"]
