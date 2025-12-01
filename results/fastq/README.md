# Results fastq Directory

This is a directory for the FASTQ files dumped from SRA files. Files in this directory are not tracked by git.


## 10x FASTQ Format

```bash
# R1 should contain cell barcode (16bp) + UMI (12bp)
# R2 should contain the cDNA sequence

# Check R1 format (first read)
zcat sample_R1.fastq.gz | head -8
# Should see:
# @SRR123456.1 1 length=28
# AAACCTGAGAAACCAT...TCGCCTTGGCC  # 28bp total
# +SRR123456.1 1 length=28
# AAAAAEEEEEEEEEEE...EEEEEEEEEEE  # Quality scores
```

