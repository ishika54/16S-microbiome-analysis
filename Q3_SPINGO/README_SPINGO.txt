SPINGO ASSIGNMENT - README
============================

1. DATASET
----------
The analysis contains 12 paired-end sequencing samples:
SRR14919235, SRR14919236, SRR14919237, SRR14919238, SRR14919239, SRR14919240, SRR14919241, SRR14919242, SRR14919243, SRR14919244, SRR14919245, SRR14919246

The final count tables contain:
- Genus-level taxa: 141
- Species-level taxa: 288

2. SOFTWARE / DATABASE
----------------------
SPINGO version: 1.3
Reference database: RDP 11.2 species database
SPINGO executable:
  /home/sourav_g/spingo/SPINGO-master/spingo

Reference database:
  /home/sourav_g/spingo/SPINGO-master/database/RDP_11.2.species.fa

3. READ PREPROCESSING
---------------------
Paired-end reads were quality filtered with Trimmomatic.

Parameters used:
  SLIDINGWINDOW:5:27
  MINLEN:100
  AVGQUAL:27

These parameters mean:
- SLIDINGWINDOW:5:27 = scan with a 5-base window and trim when average quality falls below Q27.
- MINLEN:100 = discard reads shorter than 100 bases after trimming.
- AVGQUAL:27 = require an average read quality of at least Q27.

4. SPINGO CLASSIFICATION
------------------------
The paired-end SPINGO workflow used double_end_spingo.pl.

The wrapper expects a tab-separated input describing:
  R1_path    R2_path    sample_name

The core SPINGO command used by the wrapper was:

  /home/sourav_g/spingo/SPINGO-master/spingo \
      -d /home/sourav_g/spingo/SPINGO-master/database/RDP_11.2.species.fa \
      -p 64 \
      -i $fa > $sample.spingo.out.txt

SPINGO settings:
- 64 processing threads
- k = 8
- bootstrap = 10 (default)

The SPINGO outputs were parsed to obtain genus-level and species-level read counts.

5. COUNT TABLES
---------------
The following files were generated:
- genus_raw_counts.csv
- species_raw_counts.csv

Rows are taxa and columns are samples. Values are SPINGO read counts assigned to each taxon.

6. TOTAL-SUM SCALING (TSS)
--------------------------
For each sample, TSS normalization was calculated as:

  relative_abundance = (taxon_count / sum_of_all_taxon_counts_in_sample) * 100

Example Python code:

  import pandas as pd

  counts = pd.read_csv("species_raw_counts.csv", index_col=0)
  relative_abundance = counts.div(counts.sum(axis=0), axis=1) * 100
  relative_abundance.to_csv("species_relative_abundance_TSS.csv")

The same procedure was applied to the genus count table.

The resulting TSS tables are:
- species_relative_abundance_TSS.csv
- genus_relative_abundance_TSS.csv

QC check:
Each sample sums to 100% after TSS normalization at both taxonomic levels.

7. MEAN ABUNDANCE AND SD
------------------------
Mean abundance was calculated across the 12 samples for each taxon:

  mean_abundance = relative_abundance.mean(axis=1)

Standard deviation was calculated as:

  SD = relative_abundance.std(axis=1)

The taxa were sorted by mean abundance in descending order.

8. TOP 20 TAXA
--------------
The top 20 species were selected using descending mean relative abundance.

Top-20 species output:
  top20_species_mean_abundance.csv

The corresponding genus table is:
  top20_genus_mean_abundance.csv

9. PLOTS
--------
Generated plots:
- top20_species_mean_barplot.png
- top20_species_stacked_per_sample.png
- top20_genus_mean_barplot.png
- top20_genus_stacked_per_sample.png

The required assignment plot is the sorted top-20 species mean-abundance bar graph.
The genus plots and sample-level stacked plots are included as supporting results.

10. INTERPRETATION
------------------
Main observations from the final results:
- Bacteroides was the highest mean-abundance genus (~42.87%).
- Blautia and Alistipes were the next highest genera (~10.22% and ~9.99%).
- Bacteroides vulgatus was the highest mean-abundance species (~21.28%).
- Faecalibacterium prausnitzii and Prevotella copri followed (~7.00% and ~5.89%).
- The relatively large SD values for several taxa indicate substantial sample-to-sample variation.
- The top 20 species account for ~78.29% of mean relative abundance, while the top 20 genera account for ~98.09%.

11. SUBMISSION FILES
--------------------
Recommended submission:
1. SPINGO_Assignment_Report.pdf
2. README_SPINGO.txt

The DOCX version is also provided:
3. SPINGO_Assignment_Report.docx

Supporting CSV result tables and PNG plots are included in the accompanying folder/ZIP.

IMPORTANT:
The SPINGO executable command above is the command represented by the submitted outputs. If your original terminal command used a different input-file path or wrapper invocation, preserve the original path/filename in your final README rather than changing the command itself.
