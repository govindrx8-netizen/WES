# Whole Exome Sequencing (WES) Pipeline

This repository contains an automated, highly configurable, batch-processing pipeline for Whole Exome Sequencing (WES) data. The pipeline is designed to work efficiently in High-Performance Computing (HPC) environments using schedulers like **PBS/Torque** or **SLURM**.

It processes cleaned FASTQ files through alignment, BAM processing, BQSR, variant calling (HaplotypeCaller), joint genotyping, and VQSR filtering. 

## Features
- **YAML-based configuration**: Manage all paths and parameters easily.
- **Batch Processing**: Group multiple samples into batch array jobs for optimal cluster usage.
- **Dual Scheduler Support**: Includes templates for both PBS and SLURM workload managers.
- **Auto-Cleanup & Backup**: Manages temporary files and backs up previous runs to prevent data loss.
- **Comprehensive Logging & QC**: Generates logs for every step and runs QC tools like `mosdepth` and `verifyBamID2`.

## Repository Contents

- `scripts/wes_pipline.sh`: The core bash pipeline script that executes the tools.
- `scripts/wes_submit.sh`: A thin wrapper script for submitting cluster array jobs in batches.
- `scripts/config.yaml`: The central configuration file.

---

## 1. Setup & Configuration

Before running the pipeline for the first time, you need to configure your environment and tool paths.

1. **Edit `config.yaml`:**
   Open `scripts/config.yaml` and update the paths to match your system. Look for instances of `/path/to/...` and replace them with your actual paths. Specifically:
   - **Directories:** Set your input, output, temporary, backup, and script directories.
   - **Reference Genome:** Path to your GRCh38 FASTA and the exome BED file.
   - **Known Sites & VQSR Resources:** Paths to dbSNP, Mills indels, Hapmap, Omni, and 1000G VCFs.
   - **Tools:** Absolute paths to the executables/JAR files for BWA, Samtools, Java, Picard, GATK, and Spack setup scripts.
   - **QC Tools:** Paths to conda environments for `mosdepth` and `verifyBamID2`.

2. **Select your Cluster Scheduler:**
   By default, the job submission commands are commented out in the scripts. You must explicitly uncomment the directives and submission commands for your cluster manager (either PBS or SLURM).

   *In `scripts/wes_pipline.sh` (Top of the file):*
   Uncomment either the `#PBS` block or `#SBATCH` block.

   *In `scripts/wes_submit.sh` (Lines 330+, 440+, 470+, 530+):*
   - Uncomment the `#PBS` or `#SBATCH` template blocks where wrapper scripts are generated.
   - Look for the `BATCH_JOB_ID=$(...)` assignment and uncomment either the `qsub` (PBS) or `sbatch` (SLURM) line.
   - Look for the `FINALIZE_JOB_ID=$(...)` assignment and uncomment either the `qsub` or `sbatch` line.

---

## 2. Input Data Preparation

Ensure your input directory (defined in `config.yaml` under `directories: input`) contains your cleaned/trimmed paired-end FASTQ files. The script automatically detects the following patterns:
- `*_1.clean.fastq.gz`
- `*_1.trimmed.fastq.gz`
- `*_1.fastq.gz`
- `*_R1*.fastq.gz`

---

## 3. Running the Pipeline

You do not run `wes_pipline.sh` directly unless testing a single sample manually. To process all samples in the input directory, run the submitter script:

```bash
cd scripts
./wes_submit.sh config.yaml
```

### What `wes_submit.sh` does:
1. Validates your `config.yaml` and lists all detected samples.
2. Backs up and cleans any previous run data from the output and temp directories.
3. Generates a temporary cluster array wrapper script.
4. Submits batch array jobs to process the samples in parallel (Alignment, BQSR, HaplotypeCaller GVCFs).
5. Submits a finalization job (dependent on the array jobs completing successfully) that performs Joint Genotyping and VQSR.

---

## 4. Pipeline Outputs

When the pipeline finishes successfully, the output directory will contain:
- `cram/`: The final analysis-ready CRAM files, indices, and reference subsets per sample.
- `vcf/`: The final, VQSR-filtered multi-sample VCF files and indices.
- `logs/`: Detailed execution logs for each sample and step.
- `qc_stats/`: Verification stats (VerifyBAMID2) and coverage depth stats (mosdepth) for all samples.

---

## Troubleshooting

- **Submission Errors:** If the script says "Did you uncomment the qsub/sbatch lines?", make sure you've edited `wes_submit.sh` to activate your chosen cluster scheduler commands.
- **File Not Found:** Double-check all the paths provided in `config.yaml`.
- **Job Failures:** Check the `logs/` directory in your output folder. Each stage of the pipeline generates a specific log block making it easy to identify which tool (BWA, Picard, GATK) failed and why.
