Assignment 1 - Quality control and taxonomic profiling of 16S rRNA data
=======================================================================

Group: Ayush Singh, Dhimant Kaul, Mohit Singh, Ishika Gupta, Ammar Jamil

Input : Samples.zip - 24 FASTQ files, 12 samples (SRR14919235-SRR14919246), R1 = _1, R2 = _2
Report: Assignment1_Report.pdf (all results, figures and interpretation)
Tools : FastQC 0.12.1, Trimmomatic, SPINGO 1.3 with the RDP 11.2 species database,
        Python 3 (pandas, numpy, matplotlib, seaborn, scipy)

Folders
  Q1_FastQC/        FastQC reports of the raw reads + summary table
  Q2_Trimmomatic/   trimming summary + FastQC reports of the trimmed reads
  Q3_SPINGO/        genus/species count tables, TSS tables, top-20 tables and plots
  Q4_Analysis/      q4_analysis.py + Q4_results/ (figures and tables)


Q1 - FastQC on the raw reads (Ayush Singh)
------------------------------------------
unzip Samples.zip -d Samples

# quality report for every file, 6 at a time
mkdir -p Q1_FastQC/fastqc_reports
fastqc -t 6 -o Q1_FastQC/fastqc_reports Samples/*.fastq.gz

# (on Windows the fastqc wrapper does not run, so the same thing was done through Java:
#  java -Xmx2g -Djava.awt.headless=true -Dfastqc.output_dir=Q1_FastQC/fastqc_reports
#       -Dfastqc.threads=6 -cp "FastQC;FastQC/*" uk.ac.babraham.FastQC.FastQCApplication Samples/*.fastq.gz)

# which quality characters occur -> only '?' (Q30) and '$' (Q3), i.e. SRA-Lite binned scores
zcat Samples/SRR14919235_1.fastq.gz | awk 'NR%4==0' | fold -w1 | sort | uniq -c

# reads flagged Q3 in each file
for f in Samples/*.fastq.gz; do
    echo "$f $(zcat $f | awk 'NR%4==0 && /\$/' | wc -l)"
done

# R1 and R2 must have the same number of reads
for f in Samples/*_1.fastq.gz; do
    echo "$f $(( $(zcat $f | wc -l) / 4 )) $(( $(zcat ${f/_1./_2.} | wc -l) / 4 ))"
done

Output: Q1_FastQC/fastqc_reports/*.html, Q1_FastQC/Q1_fastqc_summary_table.csv


Q2 - Quality trimming with Trimmomatic (Ishika Gupta)
-----------------------------------------------------
mkdir -p trimmed_reads logs
for f1 in *_1.fastq.gz; do
    sample=$(basename $f1 _1.fastq.gz)
    f2=${sample}_2.fastq.gz
    trimmomatic PE -threads 8 -phred33 $f1 $f2 \
        trimmed_reads/${sample}_1_paired.fq.gz trimmed_reads/${sample}_1_unpaired.fq.gz \
        trimmed_reads/${sample}_2_paired.fq.gz trimmed_reads/${sample}_2_unpaired.fq.gz \
        SLIDINGWINDOW:5:27 MINLEN:100 AVGQUAL:27 \
        2> logs/${sample}_trim.log
done

# pairs kept / forward only / reverse only / dropped for each sample
grep "Input Read Pairs" logs/*.log

# FastQC again on the trimmed pairs (before/after comparison)
mkdir -p Q2_Trimmomatic/fastqc_after_trimming
fastqc -t 6 -o Q2_Trimmomatic/fastqc_after_trimming trimmed_reads/*_paired.fq.gz

# Why reads were removed (report Table 3 / Figure 3): each raw read was run through the same
# rules in Python (Trimmomatic scores N as Q0) and the cause was recorded. This reproduced the
# paired output read for read.
#   def kept_length(seq, qual):
#       q = [0 if b == "N" else ord(c) - 33 for b, c in zip(seq, qual)]
#       if sum(q[:5]) < 27 * 5: return 0                   # first window already too low
#       keep, tot = len(q), sum(q[:5])
#       for i in range(len(q) - 5):                         # SLIDINGWINDOW:5:27
#           tot += q[i + 5] - q[i]
#           if tot < 27 * 5: keep = i + 1; break
#       while keep < len(q) and q[keep] >= 27: keep += 1  # keep good bases of the failing window
#       if keep < 100 or sum(q[:keep]) / keep < 27: return 0   # MINLEN:100, AVGQUAL:27
#       return keep
#   cause for a removed read: '$' in quality -> Q3-flagged; 'N' in sequence -> N; else -> < 100 bp

Output: trimmed_reads/*_paired.fq.gz (input for SPINGO, kept in trimmed_reads_for_spingo.zip),
        Q2_Trimmomatic/q2_trimming_summary.csv, Q2_Trimmomatic/fastqc_after_trimming/*.html


Q3 - Taxonomic classification with SPINGO (Mohit Singh)
-------------------------------------------------------
SPINGO executable : /home/sourav_g/spingo/SPINGO-master/spingo
Database          : /home/sourav_g/spingo/SPINGO-master/database/RDP_11.2.species.fa
Settings          : 64 threads, k = 8, 10 bootstraps (SPINGO defaults)

# double_end_spingo.pl takes a tab-separated list, one sample per line:
#   <R1_paired.fq.gz> <tab> <R2_paired.fq.gz> <tab> <sample_name>
perl double_end_spingo.pl sample_list.txt

# for each sample the script joins R1 and R2, converts to FASTA and runs:
/home/sourav_g/spingo/SPINGO-master/spingo \
    -d /home/sourav_g/spingo/SPINGO-master/database/RDP_11.2.species.fa \
    -p 64 -i $sample.fasta > $sample.spingo.out.txt

# Genus counts come from column 5 and species counts from column 7 of each
# .spingo.out.txt; reads marked AMBIGUOUS or unclassified at a level are not counted.
# -> genus_raw_counts.csv (141 genera), species_raw_counts.csv (288 species)

# Total-sum scaling, mean, SD and top 20 (same code for the genus table)
import pandas as pd
counts = pd.read_csv("species_raw_counts.csv", index_col=0)
rel = counts.div(counts.sum(axis=0), axis=1) * 100          # every sample sums to 100%
samples = list(rel.columns)
rel["Mean"] = rel[samples].mean(axis=1)
rel["SD"] = rel[samples].std(axis=1)
rel = rel.sort_values("Mean", ascending=False)
rel.to_csv("species_relative_abundance_TSS.csv")
rel.head(20).to_csv("top20_species_mean_abundance.csv")

Output: Q3_SPINGO/*_raw_counts.csv, *_relative_abundance_TSS.csv, top20_*_mean_abundance.csv,
        top-20 bar plots (mean abundance, sorted) and per-sample stacked plots


Q4 - Genus vs species comparison (Dhimant Kaul)
-----------------------------------------------
pip install pandas numpy matplotlib seaborn scipy
cd Q4_Analysis
python3 q4_analysis.py                        # reads ../Q3_SPINGO, writes Q4_results/
python3 q4_analysis.py path/to/Q3_SPINGO      # if the Q3 folder is somewhere else

What the script computes:
  - stacked bars of the top 10 genera and species per sample (rest = Other)
  - heatmaps of the top 15 taxa, log10(% + 0.01)
  - Shannon index and number of taxa per sample, from the raw counts (not rarefied)
  - Bray-Curtis dissimilarity between samples, from the TSS tables
  - core taxa (detected in all 12 samples, with the number of samples above 0.1%)
  - unique taxa (detected in one sample only, at >= 0.1%)
  - dominant genus and species per sample, CV of the top 10 genera

Output: Q4_results/fig1_stacked_genus_vs_species.png, fig2_heatmaps_top15.png,
        fig3_braycurtis.png and 12 CSV tables

Note: the Q3 and Q4 figures in the PDF were redrawn with matplotlib from these same tables
so they read clearly on A4 (same values, different layout).
apps-fileview.texmex_20261207.08_p0
README.txt
Displaying README.txt.
