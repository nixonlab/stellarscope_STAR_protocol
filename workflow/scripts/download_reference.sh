#! /bin/bash
url="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/star/v2_7_10a/modified_star2.7.10a-Human-GENCODE-build-GRCh38-43.tar"
if [[ ! -e resources/reference_genome/star/Genome ]]; then
  # Download file
  if [[ ! -f resources/reference_genome/$(basename $url) ]]; then
    curl -L -O --output-dir resources/reference_genome $url
  fi

  # Extract file
  if [[ -f resources/reference_genome/$(basename $url) ]]; then
    tar -C resources/reference_genome -xf resources/reference_genome/$(basename $url)
  else
    echo "File not found: resources/reference_genome/$(basename $url)"
  fi
fi
Endogenous Retrotransposable Elements & Human Diseases Conference