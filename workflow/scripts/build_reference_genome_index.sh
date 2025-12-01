#!/bin/bash

# Script: build_reference_genome_index.sh
# Purpose: Build STAR reference genome index for GRCh38 with GENCODE v44 annotations
# Usage: ./build_reference_genome_index.sh [--remove-sources] [--force]

# This script is designed to yield a genome index as similar as possible to the one used by 10x genomics Cell Ranger References 2024-A (March 13, 2024)
# https://www.10xgenomics.com/support/software/cell-ranger/downloads/cr-ref-build-steps

# The script automatically adapts to available memory
# if you have less than 30 GB RAM available,
# it will use sparse indexing and reduced thread counts,
# which increases build time but reduces memory requirements.
#
# If you generate a genome index with low resources (i.e. --genomeSAsparseD 2)
# it will only be usable with STAR alignment runs that also specify --genomeSAsparseD 2

set -euo pipefail  # Exit on error, undefined variables, pipe failures

# Timing function
timer_start() {
    STEP_START=$(date +%s)
}

timer_end() {
    local step_name="$1"
    local STEP_END=$(date +%s)
    local ELAPSED=$((STEP_END - STEP_START))
    local MINUTES=$((ELAPSED / 60))
    local SECONDS=$((ELAPSED % 60))
    echo "✓ $step_name completed in ${MINUTES}m ${SECONDS}s"
}

# Overall script timing
SCRIPT_START=$(date +%s)

# Parse command line arguments
REMOVE_SOURCES=false
FORCE_REBUILD=false
while [[ $# -gt 0 ]]; do
    case $1 in
        --remove-sources)
            REMOVE_SOURCES=true
            shift
            ;;
        --force)
            FORCE_REBUILD=true
            shift
            ;;
        -h|--help)
            echo "Usage: $0 [--remove-sources] [--force]"
            echo ""
            echo "Options:"
            echo "  --remove-sources    Remove downloaded source files after processing to save space"
            echo "  --force            Force rebuild of all steps even if outputs exist"
            echo "  -h, --help         Show this help message"
            exit 0
            ;;
        *)
            echo "Unknown option: $1"
            echo "Use -h or --help for usage information"
            exit 1
            ;;
    esac
done

# Genome metadata
genome="GRCh38"
version="2024-A"

# Set base output directory
base_dir="resources/reference_genome"
mkdir -p "$base_dir"

# Set up source and build directories
build="${base_dir}/GRCh38-GENCODEv44_build"
mkdir -p "$build"

# Download source files if they do not exist in reference_sources/ folder
source="${base_dir}/reference_sources"
mkdir -p "$source"

# Using release 109 FASTA for GRCh38 instead of release 110 FASTA -- release 110 moved from GRCh38.p13 to GRCh38.p14,
# which unmasked the pseudo-autosomal region. This causes ambiguous mappings to PAR locus genes.
# No other sequence changes were made to the primary assembly.
fasta_url="http://ftp.ensembl.org/pub/release-109/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
fasta_in="${source}/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
gtf_url="http://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.primary_assembly.annotation.gtf.gz"
gtf_in="${source}/gencode.v44.primary_assembly.annotation.gtf"

echo "Building Reference Genome Index"
echo "output directory: $base_dir"
echo "Started at: $(date)"
if [ "$REMOVE_SOURCES" = true ]; then
    echo "Downloaded source files will be removed after processing"
fi
if [ "$FORCE_REBUILD" = true ]; then
    echo "Force rebuild enabled: all steps will be reexecuted"
fi
echo ""

# Step 1: Download FASTA
if [ ! -f "$fasta_in" ] || [ "$FORCE_REBUILD" = true ]; then
    echo "[Step 1/7] downloading genome FASTA"
    timer_start
    curl -sS "$fasta_url" | zcat > "$fasta_in"
    timer_end "FASTA download"
else
    echo "[Step 1/7] FASTA file already exists, skipping download ✓"
fi

# Step 2: Download GTF
if [ ! -f "$gtf_in" ] || [ "$FORCE_REBUILD" = true ]; then
    echo "[Step 2/7] Downloading gene annotations GTF"
    timer_start
    curl -sS "$gtf_url" | zcat > "$gtf_in"
    timer_end "GTF download"
else
    echo "[Step 2/7] GTF file already exists, skipping download ✓"
fi

# Check file sizes before processing
if [ -f "$fasta_in" ] && [ -f "$gtf_in" ]; then
    echo ""
    echo "Source file sizes:"
    ls -lh "$fasta_in" "$gtf_in" | awk '{print "  " $9 ": " $5}'
fi

# Step 3: Process FASTA
fasta_modified="$build/$(basename "$fasta_in").modified"
if [ ! -f "$fasta_modified" ] || [ "$FORCE_REBUILD" = true ]; then
    echo ""
    echo "[Step 3/7] processing FASTA file"
    timer_start
    
    # Modify sequence headers in the Ensembl FASTA to match the file
    # "GRCh38.primary_assembly.genome.fa" from GENCODE. Unplaced and unlocalized
    # sequences such as "KI270728.1" have the same names in both versions.
    #
    # Input FASTA:
    #   >1 dna:chromosome chromosome:GRCh38:1:1:248956422:1 REF
    #
    # Output FASTA:
    #   >chr1 1
    # sed commands:
    # 1. Replace metadata after space with original contig name, as in GENCODE
    # 2. Add "chr" to names of autosomes and sex chromosomes
    # 3. Handle the mitochrondrial chromosome
    cat "$fasta_in" \
        | sed -E 's/^>(\S+).*/>\1 \1/' \
        | sed -E 's/^>([0-9]+|[XY]) />chr\1 /' \
        | sed -E 's/^>MT />chrM /' \
        > "$fasta_modified"
    
    timer_end "FASTA processing"
else
    echo ""
    echo "[Step 3/7] Processed FASTA already exists, skipping ✓"
fi

# Step 4: Process GTF
gtf_modified="$build/$(basename "$gtf_in").modified"
if [ ! -f "$gtf_modified" ] || [ "$FORCE_REBUILD" = true ]; then
    echo ""
    echo "[Step 4/7] Processing GTF file"
    timer_start
    
    # Remove version suffix from transcript, gene, and exon IDs in order to match
    # previous Cell Ranger reference packages
    #
    # Input GTF:
    #     ... gene_id "ENSG00000223972.5"; ...
    # Output GTF:
    #     ... gene_id "ENSG00000223972"; gene_version "5"; ...
    # Pattern matches Ensembl gene, transcript, and exon IDs for human or mouse:
    ID="(ENS(MUS)?[GTE][0-9]+)\.([0-9]+)"
    cat "$gtf_in" \
        | sed -E 's/gene_id "'"$ID"'";/gene_id "\1"; gene_version "\3";/' \
        | sed -E 's/transcript_id "'"$ID"'";/transcript_id "\1"; transcript_version "\3";/' \
        | sed -E 's/exon_id "'"$ID"'";/exon_id "\1"; exon_version "\3";/' \
        > "$gtf_modified"
    
    timer_end "GTF processing"
else
    echo ""
    echo "[Step 4/7] Processed GTF already exists, skipping ✓"
fi

# Step 5: Create gene allowlist
gene_allowlist="${build}/gene_allowlist"
if [ ! -f "$gene_allowlist" ] || [ "$FORCE_REBUILD" = true ]; then
    echo ""
    echo "[Step 5/7] Creating gene allowlist"
    timer_start
    
    # Define string patterns for GTF tags
    # NOTES:
    # Since Ensembl 110, polymorphic pseudogenes are now just protein_coding.
    # Readthrough genes are annotated with the readthrough_transcript tag.
    BIOTYPE_PATTERN=\
"(protein_coding|protein_coding_LoF|lncRNA|\
IG_C_gene|IG_D_gene|IG_J_gene|IG_LV_gene|IG_V_gene|\
IG_V_pseudogene|IG_J_pseudogene|IG_C_pseudogene|\
TR_C_gene|TR_D_gene|TR_J_gene|TR_V_gene|\
TR_V_pseudogene|TR_J_pseudogene)"
    GENE_PATTERN="gene_type \"${BIOTYPE_PATTERN}\""
    TX_PATTERN="transcript_type \"${BIOTYPE_PATTERN}\""
    READTHROUGH_PATTERN="tag \"readthrough_transcript\""
    
    # Construct the gene ID allowlist. We filter the list of all transcripts
    # based on these criteria:
    #   - allowable gene_type (biotype)
    #   - allowable transcript_type (biotype)
    #   - no "readthrough_transcript" tag
    # We then collect the list of gene IDs that have at least one associated
    # transcript passing the filters.
    cat "$gtf_modified" \
        | awk '$3 == "transcript"' \
        | grep -E "$GENE_PATTERN" \
        | grep -E "$TX_PATTERN" \
        | grep -Ev "$READTHROUGH_PATTERN" \
        | sed -E 's/.*(gene_id "[^"]+").*/\1/' \
        | sort \
        | uniq \
        > "$gene_allowlist"
    
    timer_end "Gene allowlist creation"
else
    echo ""
    echo "[Step 5/7] Gene allowlist already exists, skipping ✓"
fi

# Step 6: Filter GTF
gtf_filtered="${build}/$(basename "$gtf_in").filtered"
if [ ! -f "$gtf_filtered" ] || [ "$FORCE_REBUILD" = true ]; then
    echo ""
    echo "[Step 6/7] Filtering GTF based on allowlist"
    timer_start
    
    # Get line count
    total_lines=$(wc -l < "$gtf_modified")
    echo "Processing $total_lines lines"
    
    # NOTES:
    # Since Ensembl 110, the PAR locus genes are included on chrY as copies of chrX
    # Using the GRCh38.p13 assembly hard masks these regions on chrY, but removing the
    # chrY PAR genes is still desirable so they do not end up as extra entries in the output.
    # The awk command below excludes all PAR_Y genes, including XGY2.
    # The non-coding gene XGY2 straddles the PAR1 boundary on chrY, and is homologous to XG on chrX.
    # GRCh38-2024-A excludes XGY2, but includes SRY and ENSG00000286130, which are in an intron of XGY2,
    # and RPS4Y1, which overlaps XGY2.
    
    # Copy header lines beginning with "#"
    grep -E "^#" "$gtf_modified" > "$gtf_filtered"
    
    # the original code had grep which was linear and taking forever 
    # try awk for efficient filtering with hash table lookup
    awk -F'\t' -v total="$total_lines" ' 
        # process allow list
        # this is only true while reading the first file
        NR==FNR {
            # emove quotes and extract gene ID
            gsub(/"/, "", $0)
            # the allowlist contains: gene_id "ENSGXXXXX"
            if (index($0, "gene_id") > 0) {
                split($0, parts, " ")
                if (length(parts) >= 2) {
                    allowed[parts[2]] = 1
                }
            }
            # dont run other blocks
            next
        }
        # Process GTF file
        {
            # Extract gene_id from attributes column (column 9)
            gene_id = ""
            n = split($9, attrs, ";")
            for (i = 1; i <= n; i++) {
                if (index(attrs[i], "gene_id") > 0) {
                    # when you find an attribute containing gene_id 
                    # demove the leading whitespace and split on quotations to
                    # get the actual value and store it
                    gsub(/^[[:space:]]+/, "", attrs[i])
                    split(attrs[i], id_parts, "\"")
                    if (length(id_parts) >= 2) {
                        gene_id = id_parts[2]
                        break
                    }
                }
            }
            # check whether the gene id is in the allowed list
            # exclude the par genes on chrY
            if (gene_id != "" && gene_id in allowed) {
                if ($1 != "chrY" || ($1 == "chrY" && $4 >= 2752083 && $4 < 56887903 && index($9, "ENSG00000290840") == 0)) {
                    print
                }
            }
        }
        END {
            printf "\nFiltering complete\n" > "/dev/stderr"
        }
    ' "$gene_allowlist" "$gtf_modified" >> "$gtf_filtered"
    
    timer_end "GTF filtering"

else
    echo ""
    echo "[Step 6/7] Filtered GTF already exists, skipping ✓"
fi

# Remove source files if requested
if [ "$REMOVE_SOURCES" = true ]; then
    echo ""
    echo "removing source files to save space."
    rm -f "$fasta_in" "$gtf_in"
    # Remove source directory if empty
    rmdir "$source" 2>/dev/null || true
    echo "Source files removed"
fi

# Step 7: STAR index
star_index_dir="${base_dir}/indices/${genome}-${version}_STAR_index"
# Check if STAR index exists
if [ ! -f "$star_index_dir/SAindex" ] || [ ! -f "$star_index_dir/Genome" ] || [ "$FORCE_REBUILD" = true ]; then
    echo ""
    echo "[Step 7/7] Building STAR index"

    # check memory availability
    total_gb=$(awk '/MemTotal/ {print int($2/1024/1024)}' /proc/meminfo)
    available_gb=$(awk '/MemAvailable/ {print int($2/1024/1024)}' /proc/meminfo)
    
    echo "Total RAM: ${total_gb} GB"
    echo "Available RAM: ${available_gb} GB"

    # Non-interactive warnings with automatic continuation
    if [ $available_gb -lt 16 ]; then
        echo ""
        echo "WARNING: available memory is too low (${available_gb} GB)"
        echo "════════════════════════════════════════════════════════════════"
        echo "STAR genome generation typically needs 30-50GB for a human genome"
        echo ""
        echo "Proceeding with low-memory mode:"
        echo "  Using sparse suffix arrays"
        echo "  Reduced thread count"
        echo "  Increased disk usage"
        echo "  Indexing will take SIGNIFICANTLY longer (hours)"
        echo ""
        echo "If this fails, consider:"
        echo "  Using a high-memory compute node"
        echo "  Closing other applications"
        echo "  Downloading pre-built indices"
        echo "════════════════════════════════════════════════════════════════"
        echo ""
        echo "Continuing in 5 seconds..."
        sleep 5
    elif [ $available_gb -lt 30 ]; then
        echo ""
        echo "Warning: Sub-optimal memory (${available_gb} GB available)"
        echo "Indexing will work but may be slower than usual."
        echo ""
    fi

    # Calculate memory limit (80% of available, with bounds)
    star_ram_bytes=$((available_gb * 1024 * 1024 * 1024 * 80 / 100))
    min_ram=$((15 * 1024 * 1024 * 1024))
    max_ram=$((120 * 1024 * 1024 * 1024))
    
    if [ $star_ram_bytes -lt $min_ram ]; then
        star_ram_bytes=$min_ram
    elif [ $star_ram_bytes -gt $max_ram ]; then
        star_ram_bytes=$max_ram
    fi
    
    # Choose parameters based on memory
    if [ $available_gb -ge 50 ]; then
        sparse_d=1
        chr_bin_bits=""
        threads=$(nproc)
    elif [ $available_gb -ge 30 ]; then
        sparse_d=1
        chr_bin_bits=""
        threads=$(nproc)
    elif [ $available_gb -ge 16 ]; then
        sparse_d=2
        chr_bin_bits="--genomeChrBinNbits 15"
        threads=$(($(nproc) / 2))
    else
        sparse_d=3
        chr_bin_bits="--genomeChrBinNbits 16"
        threads=2
    fi
    
    echo "STAR configuration:"
    echo "  RAM limit: $((star_ram_bytes / 1024 / 1024 / 1024)) GB"
    echo "  Threads: $threads"
    echo "  Sparse level: $sparse_d"
    
    timer_start
    
    mkdir -p "$star_index_dir"
    
    # Run STAR with adaptive parameters
    STAR --runThreadN $threads \
        --runMode genomeGenerate \
        --genomeDir "$star_index_dir" \
        --genomeFastaFiles "$fasta_modified" \
        --sjdbGTFfile "$gtf_filtered" \
        --sjdbOverhang 100 \
        --limitGenomeGenerateRAM $star_ram_bytes \
        --genomeSAsparseD $sparse_d \
        $chr_bin_bits
    
    timer_end "STAR index building"
else
    echo ""
    echo "[Step 7/7] STAR index already exists, skipping ✓"
fi


# Calculate total time
SCRIPT_END=$(date +%s)
TOTAL_ELAPSED=$((SCRIPT_END - SCRIPT_START))
TOTAL_MINUTES=$((TOTAL_ELAPSED / 60))
TOTAL_SECONDS=$((TOTAL_ELAPSED % 60))

echo "Reference genome index built successfully!"
echo "total time: ${TOTAL_MINUTES}m ${TOTAL_SECONDS}s"
echo "Completed at: $(date)"
echo ""
echo "Outputs:"
echo "  Index location: $star_index_dir"
echo "  Processed FASTA: $fasta_modified"
echo "  filtered GTF: $gtf_filtered"

# final disk usage
echo ""
echo "Final disk usage:"
du -sh "${base_dir}"/* 2>/dev/null | sort -h
