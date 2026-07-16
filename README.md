# stellarscope_STAR_protocol

## clone STAR protocol repository 

To begin, clone the repository to your local machine or computing cluster using the following command:

```bash
git clone git@github.com:nixonlab/stellarscope_STAR_protocol.git
```
This will create a directory called stellarscope_STAR_protocol containing subdirectories for scripts, resources, data, and results. Navigate into this directory, which will serve as your working directory for the remainder of the protocol.

```bash
cd stellarscope_STAR_protocol
```

Alternatively, you can download the repository as a compressed archive directly from GitHub.

Feel free to explore the directory structure 

```bash
ls results
ls resources
```

## Create STAR protocol conda environment

Conda environments provide a way to encapsulate dependencies for different analysis projects. Each self-contained environment can have its own set of packages and specific versions, ensuring reproducibility and preventing conflicts between different projects.

First, ensure that conda is installed and your base environment is activated. If you do not have conda installed, we recommend installing [Miniforge](https://github.com/conda-forge/miniforge). Once installed, activate the base environment:

```bash
conda activate
```

Create the protocol environment from the provided YAML file. We use mamba (a faster alternative to conda) in this example, but you can substitute conda if you prefer:

```bash

mamba env create -f workflow/envs/stellarscope_STAR_protocol.yaml

# On Mac systems with Apple Silicon, you may need to specify the architecture: 
# CONDA_SUBDIR=osx-64 mamba env create -f workflow/envs/stellarscope_STAR_protocol.yaml
```
This installation process typically takes 10-25 minutes depending on your internet connection and system.

Once the environment is created, activate it:

```bash
conda activate stellarscope_protocol

# test stellarscope installation 
stellarscope --version
```

You will need to activate this environment each time you start a new terminal session to run the protocol commands.

This protocol was developed and tested using Stellarscope version 1.5. Software evolves continuously, and future versions of Stellarscope may introduce new features, optimizations, or changes to command-line interfaces. If you choose to use a version of Stellarscope different from 1.5.0, please be aware that:
- Command-line options, flags, or their default behaviors may differ from what is shown in this protocol
- New features may be available that are not covered in this protocol

We strongly recommend:
- Always consult the current documentation at https://github.com/nixonlab/stellarscope
- Check the CHANGELOG or release notes when using a different version to understand what has changed
- Run `stellarscope --version` to confirm which version you are using


## Obtain scRNA-seq data

For this protocol, we use publicly available single-nucleus RNA-seq data from human subcutaneous adipose tissue (hSAT), originally published in Lazarescu, Or, et al. "[Human subcutaneous and visceral adipocyte atlases uncover classical and nonclassical adipocytes and depot-specific patterns](https://pubmed.ncbi.nlm.nih.gov/39856219/)." Nature Genetics 57.2 (2025): 413-426.

The data are from donor 3399 and were deposited in the Gene Expression Omnibus (GEO) under accession [GSM8619173](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8619173). This sample consists of two SRA accession numbers SRR31277936 and SRR31277937.

Create a directory to store the downloaded SRA files and download the SRA files using the `prefetch` command from SRA Toolkit. This downloads the data in SRA's compressed format.

This step downloads approximately 11 GB of data and takes approximately 12 minutes depending on your internet connection.

```bash
# create directory for the sample SRA files
mkdir -p results/sra/hSAT

# prefetch human subcutaneous adipose tissue (hSAT) sample SRA files
prefetch --output-directory results/sra/hSAT/ SRR31277936 SRR31277937

```

Create a directory for the output FASTQ files and convert the SRA files to FASTQ format using `parallel-fastq-dump`.

The `$(nproc --ignore=2)` command automatically detects the number of available CPU cores on your system and reserves two for system processes, preventing your computer from becoming unresponsive. Alternatively, you can manually specify the number of threads (e.g., `--threads 8`)


```bash
# create directories for outputs
mkdir -p results/fastq/hSAT

# Dump SRA files to FASTQ files 
for sra_id in SRR31277936 SRR31277937; do
    parallel-fastq-dump --sra-id results/sra/hSAT/$sra_id/$sra_id.sra --threads $(nproc --ignore=2) --outdir results/fastq/hSAT/ --split-3 --origfmt --gzip
done

```

This conversion takes approximately 28 minutes and produces four FASTQ files:
- SRR31277936_1.fastq.gz and SRR31277936_2.fastq.gz
- SRR31277937_1.fastq.gz and SRR31277937_2.fastq.gz 

The FASTQ files are compressed with gzip to save disk space (approximately 20 GB total).



## Obtain resources

### Reference genome STAR index

Building a STAR genome index is a time-consuming and memory-intensive step. To ensure reproducibility and save 
computational resources, this protocol uses a pre-built index. For this protocol, we use the human reference genome 
(GRCh38) with GENCODE v43 gene annotations, hosted as a public resource by the
(Broad Institute)[https://console.cloud.google.com/storage/browser/gcp-public-data--broad-references].
We have provided a convenience [script](./workflow/scripts/download_reference.sh) that handles the download and extraction:

```bash
# Run the script to download the pre-built index
workflow/scripts/download_reference.sh

# expected MD5 checksum of download: fc6a1266ff3f84b18fce26b8ed1c9c19 

# See the file you have downloaded and the unpacked index
ls resources/reference_genome
```


### Cell barcode whitelist

Download and decompress the whitelist for 10x Genomics Chromium Single Cell 3' v3 chemistry, which is compatible with the hSAT sample data.

```bash
curl -o resources/whitelist/3M-february-2018.txt.gz "https://teichlab.github.io/scg_lib_structs/data/10X-Genomics/3M-february-2018.txt.gz"

gunzip resources/whitelist/3M-february-2018.txt.gz
```

If you are analyzing data generated with a different 10x chemistry version or a different single-cell platform, download the appropriate whitelist for your data. Common whitelists are available at https://teichlab.github.io/scg_lib_structs/ or from the manufacturer's website.


### Telescope TE Annotation 

Stellarscope requires a GTF file defining the genomic coordinates and identities of transposable elements, but is completely annotation-agnostic, it can work with any properly formatted TE annotation. 

For this protocol, we use the Telescope TE annotation database which provides curated annotations for human TEs, specifically L1 and HERV elements. In this annotation, each TE locus is defined with precise genomic coordinates (chromosome, start, end positions) and metadata including the TE family classification (e.g., ERVL, ERVK, L1), specific subfamily names (e.g., ERV3-16A3_I-int, HERVK9-int), and unique locus identifiers. This annotation format allows Stellarscope to track expression at individual TE copies rather than just TE families. 

While we demonstrate an Stellarscope analysis with this human annotation, Stellarscope works equally well with RepeatMasker output, custom annotations, or TE annotations from any organism, the tool simply requires a GTF file with TE coordinates, making it universally applicable across species and research contexts.

```bash
curl -L -o resources/te_annotation/retro.hg38.v1.gtf "https://github.com/mlbendall/telescope_annotation_db/raw/refs/heads/master/builds/retro.hg38.v1/transcripts.gtf"

#File size: 19 Mb
#Expected MD5 checksum: c07cf115c1f957b3020efc547f3847fa
```

## Alignment

This step aligns the sequencing reads to the reference genome using STAR (Spliced Transcripts Alignment to a Reference), configured specifically for 10x Genomics 3' v3.1 Gene Expression data. This command's configuration closely mimics Cell Ranger's alignment strategy. 
 
On macOS, due to a known limitation with `--readFilesCommand`, users must either decompress FASTQ files first or run STAR in a Linux Docker container. 

```bash
# create directories for outputs
mkdir -p results/star_alignment_multi/hSAT
```
hSAT samples alignment


```bash

STAR \
  --runThreadN $(nproc --ignore=2) \
  --genomeDir resources/reference_genome/star \
  --readFilesIn \
    results/fastq/hSAT/SRR31277936_2.fastq.gz,results/fastq/hSAT/SRR31277937_2.fastq.gz \
    results/fastq/hSAT/SRR31277936_1.fastq.gz,results/fastq/hSAT/SRR31277937_1.fastq.gz \
  --readFilesCommand gunzip -c \
  --soloCBwhitelist resources/whitelist/3M-february-2018.txt \
  --soloType CB_UMI_Simple \
  --soloCBstart 1 --soloCBlen 16 \
  --soloUMIstart 17 --soloUMIlen 12 \
  --outSAMattributes NH HI AS nM MD CR CY UR UY CB UB GX GN sS sQ sM \
  --outSAMtype BAM SortedByCoordinate \
  --outFilterScoreMin 30 \
  --outFilterMultimapNmax 200 \
  --outFilterMultimapScoreRange 5 \
  --soloCellFilter EmptyDrops_CR \
  --outFileNamePrefix results/star_alignment_multi/hSAT/ \
  --outTmpDir results/star_alignment_multi/hSAT/_STARtmp
```

### STAR output directory structure:

```bash
tree results/star_alignment_multi/hSAT/
```

Output:

```
results/star_alignment_multi/hSAT/
├── Aligned.sortedByCoord.out.bam
├── Log.final.out
├── Log.out
├── Log.progress.out
├── SJ.out.tab
└── Solo.out
    ├── Barcodes.stats
    └── Gene
        ├── Features.stats
        ├── filtered
        │   ├── barcodes.tsv
        │   ├── features.tsv
        │   └── matrix.mtx
        ├── raw
        │   ├── barcodes.tsv
        │   ├── features.tsv
        │   └── matrix.mtx
        ├── Summary.csv
        └── UMIperCellSorted.txt
```

## Stellarscope Cellsort

We are using the starsolo filtered barcodes so there's no header, however
`--filtered_bc_skip` argument to stellarscope cellsort and stellarscope assign to skip lines at the beginning of the barcode file, when the file includes header lines.


```bash
mkdir -p results/stellarscope/hSAT


stellarscope cellsort \
  --nproc $(nproc --ignore=2) \
  --tempdir /tmp \
  --outfile results/stellarscope/hSAT/Aligned.sortedByCB.bam \
  results/star_alignment_multi/hSAT/Aligned.sortedByCoord.out.bam \
  results/star_alignment_multi/hSAT/Solo.out/Gene/filtered/barcodes.tsv

ls results/stellarscope/hSAT/
# Aligned.sortedByCB.bam
```

# Stellarscope Pseudobulk


```bash
stellarscope assign \
    --exp_tag pseudobulk \
    --outdir results/stellarscope/hSAT \
    --nproc $(nproc --ignore=2) \
    --pooling_mode pseudobulk \
    --stranded_mode F \
    --updated_sam \
    results/stellarscope/hSAT/Aligned.sortedByCB.bam \
    resources/te_annotation/retro.hg38.v1.gtf \
    --logfile results/stellarscope/hSAT/pseudobulk_assign.log

   
ls results/stellarscope/hSAT/

```


## Stellarscope resolve

This step resolves UMI conflicts between transposable elements and canonical genes. During the assignment step, some UMIs may have been counted for both a TE and a canonical gene due to overlapping annotations or ambiguous alignments. Stellarscope resolve identifies these conflicting UMIs and applies a prioritization strategy that favors canonical genes over TEs, ensuring each UMI is counted only once in the final count matrix.

Resolve UMI conflicts between TEs and canonical genes:

```bash
stellarscope resolve --exp_tag pseudobulk results/stellarscope/hSAT

```

This command automatically detects and uses the output files from the previous assign step. You can also specify inputs manually if needed:

```bash
stellarscope resolve \
    --checkpoint pseudobulk-checkpoint.final.pickle \
    --updated_bam pseudobulk-updated.bam \
    --counts_mtx pseudobulk-TE_counts.mtx \
    --features_tsv pseudobulk-features.tsv \
    --barcodes_tsv pseudobulk-barcodes.tsv
```

 This approach preserves the full annotation information for accurate alignment and reassignment, then removes conflicts only at the final step to ensure clean count data.

The resolve step generates updated count matrices with conflicts removed, preparing the data for the final merge step.



## Stellarscope Merge

```bash
stellarscope merge \
  --exp_tag pseudobulk \
  results/star_alignment_multi/hSAT/Solo.out/Gene/filtered/ \
  results/stellarscope/hSAT/

```


