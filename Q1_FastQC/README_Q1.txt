Assignment 1 - Quality control and taxonomic profiling of 16S rRNA data
=======================================================================

Input: Samples.zip - 24 FASTQ files, 12 samples (SRR14919235-SRR14919246), R1 = _1, R2 = _2.
Results for each question are in the Q1-Q4 folders. Everything is written up in
Assignment1_Report.pdf (LaTeX source in Report_LaTeX/).

Tools: FastQC 0.12.1, Trimmomatic, SPINGO 1.3 (RDP 11.2 species database), Python 3
(pandas, numpy, matplotlib, seaborn, scipy).


Q1 - FastQC on the raw reads (Ayush Singh)
------------------------------------------
unzip Samples.zip -d Samples

# quality report for every file (6 files in parallel)
mkdir -p Q1_FastQC/fastqc_reports
fastqc -t 6 -o Q1_FastQC/fastqc_reports Samples/*.fastq.gz

# On Windows the fastqc wrapper does not run, so FastQC was called through Java directly:
#   java -Xmx2g -Djava.awt.headless=true -Dfastqc.output_dir=Q1_FastQC/fastqc_reports
#        -Dfastqc.threads=6 -cp "FastQC;FastQC/*" uk.ac.babraham.FastQC.FastQCApplication Samples/*.fastq.gz

# which quality characters occur -> only '?' (Q30) and '$' (Q3): SRA-Lite binned scores
zcat Samples/SRR14919235_1.fastq.gz | awk 'NR%4==0' | fold -w1 | sort | uniq -c

# reads flagged Q3 in each file
for f in Samples/*.fastq.gz; do
    echo "$f $(zcat $f | awk 'NR%4==0 && /\$/' | wc -l)"
done

# R1 and R2 must have the same number of reads
for f in Samples/*_1.fastq.gz; do
    echo "$f $(( $(zcat $f | wc -l) / 4 )) $(( $(zcat ${f/_1./_2.} | wc -l) / 4 ))"
done

Output: Q1_FastQC/fastqc_reports/*.html (open in a browser),
        Q1_FastQC/Q1_fastqc_summary_table.csv (numbers in report Table 1).

