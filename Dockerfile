FROM python:3.11-slim

WORKDIR /umivar

RUN apt-get update && apt-get install -y --no-install-recommends \
        samtools \
        gcc \
        g++ \
        libc6-dev && \
    pip install --no-cache-dir numpy pysam umi_tools pyfaidx && \
    apt-get purge -y --auto-remove gcc g++ libc6-dev && \
    rm -rf /var/lib/apt/lists/*

COPY . ./

RUN chmod +x /umivar/bin/umivar.py /umivar/src/to_fastq.sh && \
    ln -s /umivar/bin/umivar.py /usr/local/bin/umivar

ENV PATH="/umivar/bin:${PATH}" \
    PYTHONPATH="/umivar"

ENTRYPOINT ["python3", "/umivar/bin/umivar.py"]
