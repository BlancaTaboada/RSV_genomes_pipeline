# RSV Genomes Pipeline (cleaning → best-mapped reference → consensus)

This repository provides a **two-step Bash pipeline** to clean Illumina paired-end reads and generate **consensus genomes** for **Respiratory Syncytial Virus (RSV)**.
Stage 1 runs `fastp` to trim/filter reads. Stage 2 maps against multiple candidate references (Bowtie2), **selects the best-mapped reference**, and calls variants/consensus with `iVar`.

## Included scripts
- `scripts/preProcess_list_v2.sh` — Batch read cleaning using `fastp` (SGE-friendly).
- `scripts/ConsensoRSV_v2.sh` — Multi-reference mapping (Bowtie2), best-reference selection, consensus and variant calling with `iVar`.

## Requirements
- Linux or HPC environment (tested on SGE).
- Software: fastp, bowtie2, samtools, bamtools, bcftools, ivar.
- Environment variables (arrays): `$SGE_TASK_ID`, `$NSLOTS`.

## Input layout
- Paired-end FASTQ/FASTQ.GZ using the `R1_` / `R2_` naming (e.g., `SampleX_R1_001.fastq.gz`, `SampleX_R2_001.fastq.gz`).
- A text file `FileNames.txt` listing **R1 on line N** and **R2 on line N+1** per sample.

## References
Place all candidate RSV references (FASTA) in `refs/` and build Bowtie2 indexes sharing the same basename:
```
bowtie2-build RSV_A.fasta RSV_A
bowtie2-build RSV_B.fasta RSV_B
```

## Stage 1 — Read cleaning
```
qsub -R y -l h_rt=23:59:59 -pe thread 4 -t 1-100   scripts/preProcess_list_v2.sh   /path/to/FASTQ   FileNames.txt   /path/to/Results
```

## Stage 2 — Mapping + consensus (best reference per sample)
```
qsub -R y -l h_rt=23:59:59 -pe thread 2 -t 1-100   scripts/ConsensoRSV_v2.sh   /path/to/Results   FileNames.txt   /absolute/path/to/refs
```

## Outputs
- `FASTA/`: consensus (`*.ivar2.fasta.gz`), variants (`*.ivar.tsv.gz`), VCFs.
- `SAM/`, `BAM/`: alignments and indexes.
- `VIRUS/`: mapped read pairs.

## Acknowledgements
Funding was provided by the **Secretaría de Educación, Ciencia, Tecnología e Innovación de la Ciudad de México (SECTEI)** under project **SECTEI/138/2024**, granted to **Selene Zárate**.

## License
MIT License (see `LICENSE`).

## Repository layout
```
rsv-genomes-pipeline/
├─ scripts/
│  ├─ preProcess_list_v2.sh
│  └─ ConsensoRSV_v2.sh
├─ refs/
├─ examples/
│  └─ FileNames.txt
├─ docs/
│  └─ PROTOCOL.md
└─ README.md
```

## Publish to GitHub (Windows)
```
G:
cd "rsv-genomes-pipeline"
git init
git add .
git commit -m "Initial commit: RSV genomes pipeline"
git branch -M main
git remote add origin https://github.com/<YOUR_USER>/rsv-genomes-pipeline.git
git push -u origin main
```
