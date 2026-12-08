# R preinstalled on Ubuntu
FROM rocker/r-ver:4.3.3

ENV SAMTOOLS=samtools RSCRIPT=Rscript

# samtools from the Ubuntu repositories
RUN apt-get update \
    && apt-get install -y --no-install-recommends samtools \
    && rm -rf /var/lib/apt/lists/*

# R packages (--error makes the build fail if an install fails)
RUN install2.r --error readr dplyr

# Copying scripts and making them executable
COPY scripts/ /opt/scripts/
RUN chmod +x /opt/scripts/*
ENV PATH="/opt/scripts:${PATH}"

# Mount your input and output files here
WORKDIR /data

CMD ["bash"]
