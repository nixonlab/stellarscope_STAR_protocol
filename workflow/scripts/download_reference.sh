#! /bin/bash
url="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/star/v2_7_10a/modified_star2.7.10a-Human-GENCODE-build-GRCh38-43.tar"
tarball="resources/reference_genome/$(basename $url)"

if [[ ! -e resources/reference_genome/star/Genome ]]; then
  # Download file
  if [[ ! -f $tarball ]]; then
    mkdir -p $(dirname $tarball) && curl -L -o $tarball $url
  fi

  # check MD5SUM
  echo "fc6a1266ff3f84b18fce26b8ed1c9c19  $tarball" | md5sum -c - || { echo "Error: Could not verify md5sum"; exit 1; }

  # Extract file
  if [[ -f $tarball ]]; then
    tar -C resources/reference_genome -xf $tarball
  else
    echo "File not found: $tarball"
  fi
fi

