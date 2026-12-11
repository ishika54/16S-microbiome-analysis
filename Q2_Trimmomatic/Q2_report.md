# Q2: Quality Trimming using Trimmomatic — README

## Command used

Run for each of the 12 paired-end samples:

```bash
trimmomatic PE -threads 8 -phred33 <sample>_1.fastq.gz <sample>_2.fastq.gz \
  <sample>_1_paired.fq.gz <sample>_1_unpaired.fq.gz \
  <sample>_2_paired.fq.gz <sample>_2_unpaired.fq.gz \
  SLIDINGWINDOW:5:27 MINLEN:100 AVGQUAL:27
```

**Parameters used:** `SLIDINGWINDOW:5:27 MINLEN:100 AVGQUAL:27`

All 12 samples were processed using the following loop:

```bash
for f1 in *_1.fastq.gz; do
  sample=$(basename $f1 _1.fastq.gz)
  f2=${sample}_2.fastq.gz
  trimmomatic PE -threads 8 -phred33 $f1 $f2 \
    trimmed_reads/${sample}_1_paired.fq.gz trimmed_reads/${sample}_1_unpaired.fq.gz \
    trimmed_reads/${sample}_2_paired.fq.gz trimmed_reads/${sample}_2_unpaired.fq.gz \
    SLIDINGWINDOW:5:27 MINLEN:100 AVGQUAL:27 \
    2> logs/${sample}_trim.log
done
```

---

## Results

Survival statistics extracted from the Trimmomatic logs using:

```bash
grep "Input Read Pairs" logs/*.log
```

| Sample | Input Read Pairs | Both Surviving | Forward Only Surviving | Reverse Only Surviving | Dropped |
|---|---|---|---|---|---|
| SRR14919235 | 135,499 | 133,906 (98.82%) | 1,422 (1.05%) | 136 (0.10%) | 35 (0.03%) |
| SRR14919236 | 198,249 | 195,509 (98.62%) | 2,503 (1.26%) | 185 (0.09%) | 52 (0.03%) |
| SRR14919237 | 103,416 | 102,290 (98.91%) | 1,013 (0.98%) | 90 (0.09%) | 23 (0.02%) |
| SRR14919238 | 145,514 | 143,704 (98.76%) | 1,624 (1.12%) | 157 (0.11%) | 29 (0.02%) |
| SRR14919239 | 132,914 | 131,234 (98.74%) | 1,512 (1.14%) | 129 (0.10%) | 39 (0.03%) |
| SRR14919240 | 163,766 | 161,812 (98.81%) | 1,760 (1.07%) | 162 (0.10%) | 32 (0.02%) |
| SRR14919241 | 189,869 | 188,123 (99.08%) | 1,508 (0.79%) | 208 (0.11%) | 30 (0.02%) |
| SRR14919242 | 185,794 | 183,683 (98.86%) | 1,874 (1.01%) | 201 (0.11%) | 36 (0.02%) |
| SRR14919243 | 157,597 | 156,078 (99.04%) | 1,329 (0.84%) | 161 (0.10%) | 29 (0.02%) |
| SRR14919244 | 151,447 | 149,739 (98.87%) | 1,519 (1.00%) | 161 (0.11%) | 28 (0.02%) |
| SRR14919245 | 151,024 | 149,268 (98.84%) | 1,582 (1.05%) | 136 (0.09%) | 38 (0.03%) |
| SRR14919246 | 123,516 | 122,214 (98.95%) | 1,128 (0.91%) | 138 (0.11%) | 36 (0.03%) |

Retention range across all samples: **98.62% – 99.08%** pairs surviving, with only **0.02–0.03%** of read pairs dropped entirely.

---

## FastQC before/after comparison

FastQC was re-run on the trimmed paired reads:

```bash
fastqc trimmed_reads/*_paired.fq.gz -o trimmed_fastqc/
```

Module-level PASS/WARN/FAIL status (compared against raw FastQC) was unchanged across all 24 files:

| Basic Statistics | Per base sequence quality | Per sequence quality scores | Per base sequence content | Per sequence GC content | Per base N content | Sequence Length Distribution | Sequence Duplication Levels | Overrepresented sequences | Adapter Content |
|---|---|---|---|---|---|---|---|---|---|
| PASS→PASS | PASS→PASS | PASS→PASS | FAIL→FAIL | FAIL→FAIL | PASS→PASS | WARN→WARN | FAIL→FAIL | FAIL→FAIL | PASS→PASS |

**Inference:** This is expected, not a failure of trimming or of FastQC:
- Per base sequence quality and Per sequence quality scores were already PASS pre-trimming, so there was no FAIL state to correct.
- Per base sequence content and Per sequence GC content stayed FAIL because they reflect base-composition bias inherent to 16S amplicon reads (primer/conserved-region artifact), which quality trimming does not address.
- Sequence Duplication Levels and Overrepresented sequences stayed FAIL because amplicon sequencing of a conserved region inherently produces many identical reads — a library characteristic, not a quality defect.
- Sequence Length Distribution stayed WARN because MINLEN:100 only enforces a floor; reads still range 100–150 bp, so FastQC continues to flag length variability.

## Output

Trimmed paired reads (`*_paired.fq.gz`) were packaged as `trimmed_reads_for_spingo.zip` and used as input for taxonomic classification with SPINGO.
