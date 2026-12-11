# Assignment 1 – Quality Control and Taxonomic Profiling of 16S rRNA Data

**Group Members:** Ayush Singh, Dhimant Kaul, Mohit Singh, Ishika Gupta, Ammar Jamil

## Project Overview

| Parameter | Details |
|---|---|
| Input | `Samples.zip` – 24 FASTQ files, 12 samples |
| Sample IDs | SRR14919235–SRR14919246 |
| Read pairs | R1 = `_1`, R2 = `_2` |
| Final Report | `Assignment1_Report.pdf` |
| FastQC | 0.12.1 |
| Trimming | Trimmomatic |
| Taxonomic Classification | SPINGO 1.3 |
| Reference Database | RDP 11.2 species database |
| Programming | Python 3 (pandas, numpy, matplotlib, seaborn, scipy) |

The assignment covers raw read quality assessment, quality trimming, taxonomic classification, and downstream genus- and species-level abundance analysis.

## Directory Structure

```text
Assignment1_Submission/
│
├── Q1_FastQC/
│   └── FastQC reports of raw reads and summary table
│
├── Q2_Trimmomatic/
│   └── Trimming summary and FastQC reports of trimmed reads
│
├── Q3_SPINGO/
│   └── Genus/species count tables, TSS tables,
│       top-20 tables and plots
│
├── Q4_Analysis/
│   ├── q4_analysis.py
│   └── Q4_results/
│       └── Figures and tables
│
└── Assignment1_Report.pdf
```

---

## Q1 – Quality Control of Raw Reads

FastQC was used to assess the quality of the raw sequencing reads.

### 1. Extract input files

```bash
unzip Samples.zip -d Samples
```

### 2. Generate FastQC reports

Quality reports were generated for all FASTQ files using six threads.

```bash
mkdir -p Q1_FastQC/fastqc_reports
fastqc -t 6 -o Q1_FastQC/fastqc_reports Samples/*.fastq.gz
```

**Windows alternative:** Since the FastQC wrapper did not run on Windows, the same operation was performed through Java.

```bash
java -Xmx2g -Djava.awt.headless=true -Dfastqc.output_dir=Q1_FastQC/fastqc_reports \
     -Dfastqc.threads=6 -cp "FastQC;FastQC/*" \
     uk.ac.babraham.FastQC.FastQCApplication Samples/*.fastq.gz
```

### 3. Quality character assessment

The quality characters occurring in the FASTQ files were examined.

```bash
zcat Samples/SRR14919235_1.fastq.gz | awk 'NR%4==0' | fold -w1 | sort | uniq -c
```

Only `?` (Q30) and `$` (Q3) were observed, indicating SRA-Lite binned quality scores.

### 4. Identify reads flagged as Q3

```bash
for f in Samples/*.fastq.gz; do
    echo "$f $(zcat $f | awk 'NR%4==0 && /\$/' | wc -l)"
done
```

### 5. Verify paired-end read counts

R1 and R2 files were checked to ensure they contained the same number of reads.

```bash
for f in Samples/*_1.fastq.gz; do
    echo "$f $(( $(zcat $f | wc -l) / 4 )) $(( $(zcat ${f/_1./_2.} | wc -l) / 4 ))"
done
```

**Output:**
- `Q1_FastQC/fastqc_reports/*.html`
- `Q1_FastQC/Q1_fastqc_summary_table.csv`

---

## Q2 – Quality Trimming with Trimmomatic

Trimmomatic was used to remove low-quality bases and reads from the paired-end sequencing data.

### 1. Quality trimming

The following parameters were used:

| Parameter | Value |
|---|---|
| Threads | 8 |
| Phred encoding | Phred33 |
| Sliding window | 5:27 |
| Minimum length | 100 bp |
| Average quality | 27 |

```bash
mkdir -p trimmed_reads logs

for f1 in *_1.fastq.gz; do
    sample=$(basename $f1 _1.fastq.gz)
    f2=${sample}_2.fastq.gz

    trimmomatic PE -threads 8 -phred33 $f1 $f2 \
        trimmed_reads/${sample}_1_paired.fq.gz \
        trimmed_reads/${sample}_1_unpaired.fq.gz \
        trimmed_reads/${sample}_2_paired.fq.gz \
        trimmed_reads/${sample}_2_unpaired.fq.gz \
        SLIDINGWINDOW:5:27 MINLEN:100 AVGQUAL:27 \
        2> logs/${sample}_trim.log
done
```

### 2. Summarize trimming results

The number of read pairs retained, forward-only reads, reverse-only reads, and dropped reads was extracted from the Trimmomatic logs.

```bash
grep "Input Read Pairs" logs/*.log
```

### 3. FastQC after trimming

FastQC was run again on the trimmed paired reads to compare read quality before and after trimming.

```bash
mkdir -p Q2_Trimmomatic/fastqc_after_trimming

fastqc -t 6 -o Q2_Trimmomatic/fastqc_after_trimming \
    trimmed_reads/*_paired.fq.gz
```

### 4. Identify reasons for read removal

To generate the analysis presented in Report Table 3 and Figure 3, each raw read was evaluated in Python using the same trimming rules.

Trimmomatic scores `N` as Q0, and the cause of removal was recorded.

The Python implementation of the trimming logic was:

```python
def kept_length(seq, qual):
    q = [0 if b == "N" else ord(c) - 33
         for b, c in zip(seq, qual)]

    if sum(q[:5]) < 27 * 5:
        return 0

    keep, tot = len(q), sum(q[:5])

    for i in range(len(q) - 5):
        tot += q[i + 5] - q[i]

        if tot < 27 * 5:
            keep = i + 1
            break

    while keep < len(q) and q[keep] >= 27:
        keep += 1

    if keep < 100 or sum(q[:keep]) / keep < 27:
        return 0

    return keep
```

The removal causes were categorized as follows:

- **Q3-flagged:** `$` present in the quality string.
- **N-containing:** `N` present in the sequence.
- **Short reads:** Reads shorter than 100 bp after trimming.

This reproduced the paired output read for read.

**Output:**
- `trimmed_reads/*_paired.fq.gz` – Input for SPINGO, also stored in `trimmed_reads_for_spingo.zip`.
- `Q2_Trimmomatic/q2_trimming_summary.csv`
- `Q2_Trimmomatic/fastqc_after_trimming/*.html`

---

## Q3 – Taxonomic Classification with SPINGO

SPINGO 1.3 was used for genus- and species-level taxonomic classification of the trimmed paired-end reads.

### 1. SPINGO configuration

| Parameter | Configuration |
|---|---|
| Executable | `/home/sourav_g/spingo/SPINGO-master/spingo` |
| Database | `RDP_11.2.species.fa` |
| Threads | 64 |
| k-mer size | 8 |
| Bootstraps | 10 (SPINGO defaults) |

### 2. Run SPINGO

`double_end_spingo.pl` was supplied with a tab-separated sample list containing one sample per line:

```text
<R1_paired.fq.gz>    <R2_paired.fq.gz>    <sample_name>
```

The classification pipeline was executed using:

```bash
perl double_end_spingo.pl sample_list.txt
```

For each sample, the script joins R1 and R2, converts the reads to FASTA format, and runs SPINGO:

```bash
/home/sourav_g/spingo/SPINGO-master/spingo \
    -d /home/sourav_g/spingo/SPINGO-master/database/RDP_11.2.species.fa \
    -p 64 -i $sample.fasta > $sample.spingo.out.txt
```

### 3. Generate taxonomic count tables

Taxonomic counts were extracted from the SPINGO output files:

- **Genus:** Column 5
- **Species:** Column 7

Reads marked as `AMBIGUOUS` or unclassified at a particular taxonomic level were not counted.

The resulting count tables contained:

| Taxonomic Level | Number of Taxa |
|---|---:|
| Genus | 141 |
| Species | 288 |

### 4. Total-Sum Scaling (TSS) and abundance analysis

Total-Sum Scaling was applied to normalize taxonomic counts into relative abundances.

The relative abundance of each taxon was calculated as:

\[
\text{Relative Abundance (\%)} =
\frac{\text{Taxon Count}}{\text{Total Sample Counts}}\times 100
\]

Mean abundance, standard deviation (SD), and top-20 taxa were then calculated.

**Python implementation:**

```python
import pandas as pd

counts = pd.read_csv("species_raw_counts.csv", index_col=0)

rel = counts.div(counts.sum(axis=0), axis=1) * 100

samples = list(rel.columns)

rel["Mean"] = rel[samples].mean(axis=1)
rel["SD"] = rel[samples].std(axis=1)

rel = rel.sort_values("Mean", ascending=False)

rel.to_csv("species_relative_abundance_TSS.csv")

rel.head(20).to_csv("top20_species_mean_abundance.csv")
```

The same procedure was applied to the genus-level count table.

**Output:**
- `*_raw_counts.csv`
- `*_relative_abundance_TSS.csv`
- `top20_*_mean_abundance.csv`
- Top-20 bar plots showing mean abundance (sorted).
- Per-sample stacked abundance plots.

All outputs were stored in `Q3_SPINGO/`.

---

## Q4 – Genus vs Species Comparison

A Python analysis script was developed to compare genus- and species-level taxonomic profiles across the 12 samples.

### 1. Install dependencies

```bash
pip install pandas numpy matplotlib seaborn scipy
```

### 2. Execute the analysis

From the assignment directory:

```bash
cd Q4_Analysis

python3 q4_analysis.py
```

To specify an alternative Q3 directory:

```bash
python3 q4_analysis.py path/to/Q3_SPINGO
```

The script reads the Q3 taxonomic abundance tables and generates results in `Q4_results/`.

### 3. Analyses performed

The script computes the following:

| Analysis | Description |
|---|---|
| Stacked bar plots | Top 10 genera and species per sample; remaining taxa grouped as Other |
| Heatmaps | Top 15 taxa using log10(% + 0.01) transformation |
| Shannon index | Diversity calculated from raw counts (not rarefied) |
| Taxa richness | Number of taxa per sample |
| Bray-Curtis dissimilarity | Pairwise sample dissimilarity calculated from TSS tables |
| Core taxa | Taxa detected in all 12 samples, with the number of samples above 0.1% |
| Unique taxa | Taxa detected in only one sample at ≥ 0.1% |
| Dominant taxa | Dominant genus and species per sample |
| Coefficient of variation | CV of the top 10 genera |

### 4. Output files

The generated results are stored in `Q4_Analysis/Q4_results/`.

Key figures:

```text
Q4_results/
│
├── fig1_stacked_genus_vs_species.png
├── fig2_heatmaps_top15.png
├── fig3_braycurtis.png
│
└── 12 CSV tables
```

---

## Final Report

The complete analysis, results, figures, and interpretations are compiled in:

**`Assignment1_Report.pdf`**
