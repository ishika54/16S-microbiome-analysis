=====================================================================
README - ASSIGNMENT 1, QUESTION 4
Comparison of genus-level and species-level taxonomic profiles
(16S rRNA data, 12 samples: SRR14919235 - SRR14919246)
=====================================================================
Task done by : [Your Name]
Group        : [Group number / members]
Script       : q4_analysis.py (Python 3)

---------------------------------------------------------------------
1. WHAT THIS STEP DOES
---------------------------------------------------------------------
Q4 uses the SPINGO classification tables produced in Q3 (raw read
counts and total-sum-scaled (TSS) relative abundances at genus and
species level) and compares the taxonomic profiles across the 12
samples. It produces:
  - genus vs species comparison (number of taxa, top-20 coverage)
  - dominant taxon per sample
  - alpha diversity (richness, Shannon index)
  - beta diversity (Bray-Curtis dissimilarity between samples)
  - consistently abundant ("core") taxa
  - taxa detected in only one sample ("unique" taxa)
  - stacked bar plots and heatmaps

No new classification or normalization is done in Q4. TSS
normalization was already performed in Q3.

---------------------------------------------------------------------
2. INPUT FILES (from the Q3_SPINGO folder)
---------------------------------------------------------------------
  genus_raw_counts.csv                 raw read counts per genus
  species_raw_counts.csv               raw read counts per species
  genus_relative_abundance_TSS.csv     TSS-normalized abundance (%) per genus
  species_relative_abundance_TSS.csv   TSS-normalized abundance (%) per species

Rows = taxa, columns = samples. The "Mean" and "SD" columns added in
Q3 are dropped by the script before analysis.

---------------------------------------------------------------------
3. FOLDER LAYOUT
---------------------------------------------------------------------
  Assignment1_Submission/
  |-- Q1_FastQC/
  |-- Q2_Trimmomatic/
  |-- Q3_SPINGO/         <- input CSVs are read from here
  |-- Q4_Analysis/       <- q4_analysis.py is here; output goes to
  |                         Q4_Analysis/Q4_results/
  |-- Report_LaTeX/
  |-- Assignment1_Report.pdf

The script locates Q3_SPINGO automatically as a sibling folder
(../Q3_SPINGO). If the Q3 folder is elsewhere, give its path as an
argument (see step 5).

---------------------------------------------------------------------
4. SOFTWARE REQUIREMENTS
---------------------------------------------------------------------
Python 3 with the libraries: pandas, numpy, matplotlib, seaborn, scipy

Install (only needed once):
  pip install pandas numpy matplotlib seaborn scipy

---------------------------------------------------------------------
5. COMMANDS USED
---------------------------------------------------------------------
# Move into the Q4 folder
cd Q4_Analysis

# Run the analysis (reads ../Q3_SPINGO, writes Q4_results/)
python3 q4_analysis.py

# Alternative: give the path to the Q3 folder explicitly
python3 q4_analysis.py "C:\path\to\Q3_SPINGO"

---------------------------------------------------------------------
6. METHODS (what the script does, step by step)
---------------------------------------------------------------------
Step 1  Load the four Q3 tables and drop the Mean/SD columns.

Step 2  Stacked bar plots (Fig 1): for each level, the 10 taxa with
        the highest mean abundance are shown per sample; all other
        taxa are summed into "Other".

Step 3  Heatmaps (Fig 2): the top 15 taxa at each level, shown as
        log10(abundance % + 0.01). The log scale keeps low-abundance
        taxa visible. A dark cell means very low or zero abundance.

Step 4  Alpha diversity (table_alpha_diversity.csv), from RAW counts:
        - richness = number of taxa with count > 0
        - Shannon index H' = -sum(p_i * ln p_i), natural log
        - total classified reads per sample

Step 5  Beta diversity (Fig 3 and Bray-Curtis tables), from TSS
        abundances: Bray-Curtis dissimilarity between every pair of
        samples (0 = identical composition, 1 = no shared taxa).

Step 6  Prevalence tables: for each taxon, the number of samples in
        which it is detected (abundance > 0), the number of samples
        where it is above 0.1%, its mean and maximum abundance, and
        the sample where the maximum occurs.

Step 7  Core taxa: taxa detected (abundance > 0) in all 12 samples.
        The "n_samples_above_0.1%" column shows which of these are
        present at a meaningful level and not just by a few reads.

Step 8  Unique taxa: taxa detected in exactly one sample, keeping
        only those with abundance >= 0.1% in that sample to avoid
        single-read noise.

Step 9  Dominant taxon per sample (highest % at genus and species
        level), coefficient of variation (CV = SD / mean) of the
        top 10 genera (low CV = stable across samples, high CV =
        varies strongly between samples), and a genus vs species
        summary (taxa counts, share of reads in the top 20 taxa).

---------------------------------------------------------------------
7. OUTPUT FILES (in Q4_Analysis/Q4_results/)
---------------------------------------------------------------------
Figures
  fig1_stacked_genus_vs_species.png   stacked bars, genus vs species
  fig2_heatmaps_top15.png             top-15 taxa heatmaps
  fig3_braycurtis.png                 sample dissimilarity heatmaps

Tables (CSV)
  table_genus_vs_species_summary.csv  number of taxa, top-20 coverage
  table_dominant_per_sample.csv       top genus and species per sample
  table_alpha_diversity.csv           richness, Shannon, total reads
  table_braycurtis_genus.csv          12 x 12 dissimilarity matrix
  table_braycurtis_species.csv        12 x 12 dissimilarity matrix
  table_genus_prevalence.csv          detection/abundance, every genus
  table_species_prevalence.csv        detection/abundance, every species
  table_core_genera.csv               genera found in all 12 samples
  table_core_species.csv              species found in all 12 samples
  table_unique_genera.csv             genera found in one sample only
  table_unique_species.csv            species found in one sample only
  table_top10_genus_CV.csv            variability of top 10 genera

Total: 3 figures + 12 tables = 15 files. A summary of the main tables
is also printed in the terminal when the script runs (for checking
only; the saved files are the results).

---------------------------------------------------------------------
8. KEY RESULTS (for verification)
---------------------------------------------------------------------
  - 141 genera and 288 species detected in total.
  - Top 20 genera cover 98.09% of mean abundance; top 20 species
    cover 78.29%, so the species level is more fragmented.
  - Bacteroides is the dominant genus in 9 of 12 samples.
  - SRR14919235: Blautia dominant (49.1%); SRR14919244: Prevotella
    dominant (39.2%); SRR14919238: Eubacterium dominant (19.7%).
  - SRR14919241 has the lowest genus-level Shannon index (0.74).
  - 24 core genera and 36 core species (detected in all 12 samples).
  - Bacteroides vulgatus is the most abundant species overall
    (mean 21.3%).
  - No genus is unique to a single sample (>= 0.1%). Two species are:
    Phascolarctobacterium succinatutens (SRR14919238, 0.43%) and
    Ruminococcus champanellensis (SRR14919239, 0.11%).

---------------------------------------------------------------------
9. NOTES AND LIMITATIONS
---------------------------------------------------------------------
  - Genus-level and species-level tables come from separate SPINGO
    classifications, each normalized to its own classified reads, so
    total reads differ between levels (e.g. SRR14919235: 183,848 at
    genus level vs 141,648 at species level). Genus and species names
    for the same sample can occasionally disagree (e.g. SRR14919235:
    Blautia at genus level, Ruminococcus gnavus at species level),
    which may reflect differences in reference taxonomy naming.
  - Species-level calls from 16S reads are less certain than genus
    calls, so species-level results should be interpreted with care.
  - "Detected in all 12 samples" can be met by very few reads; the
    0.1% column should be used to judge consistency.
  - The two unique species are present at very low abundance and
    should be treated as sample-specific detections, not strong
    findings.
  - The figures in the submitted PDF report (Figures 7, 8 and 9) were
    restyled from the same data (stacked genus/species panels, italic
    taxon names). They show the same values as the script's
    fig1, fig2 and fig3 in Q4_results/, but are not pixel-identical.
  - The summary values quoted in the report text (mean pairwise
    Bray-Curtis: 0.51 genus, 0.72 species; mean Bray-Curtis of S35 to
    the other samples: 0.83 at genus level) were calculated from the
    Bray-Curtis matrices in table_braycurtis_genus.csv and
    table_braycurtis_species.csv (mean of the off-diagonal values).
=====================================================================
