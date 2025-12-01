# Resources Directory

This directory contains subdirectories for storing large reference files and datasets required to run the analysis workflow. These files are **not tracked by Git** to keep the repository size manageable.

## Directory Structure

- `reference_genome/` - Reference genome files and indices (FASTA, BWA/STAR indices, etc.)
- `whitelist/` - Whitelist from 10x (TSV file with barcodes from the protocol)
- `te_annotation/` - Transposable element annotation files (GTF, BED, RepeatMasker files)
- `celltypes/` - Cell type annotation files (TSV)

## Important Notes

⚠️ **Files in these directories are ignored by Git** - Each subdirectory contains a `.gitignore` file that prevents tracking of downloaded files.

📦 **Large files** - These directories are meant for large genomic datasets that would be impractical to store in version control.

💾 **You must download these files** - See the main tutorial/documentation for instructions on obtaining the required reference files.

## Why This Structure?

1. **Reproducibility** - Everyone uses the same directory structure
2. **Storage efficiency** - Large files aren't duplicated in Git history  
3. **Clarity** - Clear separation between code, data, and resources
4. **Flexibility** - Users can use their own reference files if needed

## Getting Started

Before running the workflow, ensure you have downloaded and placed the required files in their respective directories. The analysis code expect to find resources in these specific locations.
