# Turner Syndrome Project - RNA-Seq Pipeline Scribing

## File Summary
Documenting the RNA-Seq analysis pipeline for Turner Syndrome iPSC data to ensure full reproducibility.

## Project Summary
The project investigates the molecular mechanisms underlying congenital heart disease in Turner Syndrome (TS), a condition caused by the partial or complete loss of the second sex chromosome. Using induced pluripotent stem cells (iPSCs) derived from individuals with mosaic TS, the team generates isogenic 45,X (TS) and 46,XX (euploid control) iPSC-derived endothelial cells. These cells are analyzed to explore the impact of sex chromosome dosage on endothelial-mesenchymal transition (EndMT) and gene regulation.

Key aims:
- Analyze differential gene expression (RNA-seq) and methylation patterns between TS and control iPSC-ECs.
- Examine cellular responses to TGF-beta exposure, an inducer of EndMT.
- Link aberrant gene expression and methylation with congenital heart defects in TS.

The goal is to define the relationship between sex chromosome dosage, EndMT dysregulation, and congenital heart disease through comprehensive multi-omics analysis.






## File Preparation with Linux

#### This section describes the full process of preparing RNA-Seq files for analysis using Linux command-line tools. All steps are documented to ensure reproducibility.

### File content:
In total, we are starting with **52 FASTQ files**. These files correspond to **13 unique sample IDs**, representing the individual cell lines from which RNA was extracted.

For each **sample ID** (e.g., `2712`), we have:
- **4 FASTQ files**:
  - 2 files for **Read 1 (R1)** and **Read 2 (R2)** (paired-end sequencing)
  - Each read pair sequenced on **2 different lanes** (Lane 1 and Lane 2)

This structure ensures redundancy and helps balance sequencing artifacts across lanes.


#### Example: FASTQ files for Sample 2712

For sample ID **2712**, we have 4 FASTQ files:
- **50_L16_2712_S76_L001_R1_001.fastq** → Lane 1, Read 1 (R1)
- **50_L16_2712_S76_L001_R2_001.fastq** → Lane 1, Read 2 (R2)
- **50_L16_2712_S76_L002_R1_001.fastq** → Lane 2, Read 1 (R1)
- **50_L16_2712_S76_L002_R2_001.fastq** → Lane 2, Read 2 (R2)

![FASTQ files list example](Screenshots/FastQ.png)

#### What are Lanes and R1/R2?

- **Lanes**  
  In high-throughput sequencing platforms like Illumina’s NovaSeq or HiSeq, the flow cell (where sequencing occurs) is partitioned into **lanes**. Each lane is an independent sequencing channel that allows multiple samples to be sequenced in parallel or the same sample to be split across lanes for technical redundancy.  

  **Why use multiple lanes?**
  - To mitigate lane-specific technical variability or artifacts.
  - To balance sequencing depth and coverage.
  - To ensure data integrity in case one lane underperforms.

  For our dataset, each library was loaded onto **two lanes (L001 and L002)** to ensure robust and balanced sequencing.

  

- **R1 / R2 (Paired-End Reads)**  
  Paired-end sequencing generates two reads per DNA fragment:
  - **Read 1 (R1)**: The sequence read from one end of the DNA fragment.
  - **Read 2 (R2)**: The sequence read from the opposite end of the same fragment.

  **Why use paired-end sequencing?**
  - Enhances alignment accuracy, especially across repetitive or ambiguous genomic regions.
  - Provides structural information about insertions, deletions, or gene fusions.
  - Improves detection of variants and increases confidence in downstream analyses.

 
In our study:
- Each sample ID has **4 FASTQ files** → (2 lanes × 2 reads)
- This structure improves coverage and reduces bias.



### <u>Concatenation of Lanes</u>

We combined the two lanes (L001 and L002) for each sample into single files per read (R1 and R2). This ensures that all reads for a sample are processed together in downstream steps.

 **We used the following Bash script (`combine_lanes.sh`) to automate the concatenation process:**
- Make sure that the script (`combine_lanes.sh`) is placed in the **same directory** where the 52 FASTQ files are located.
- This ensures that the file matching patterns work correctly and no file is missed.


```bash
#!/bin/bash

# Create output folder if it doesn't exist
mkdir -p concat

# Loop through sample IDs
for sample_id in {2715..2724}; do
    echo "🔄 Combining lanes for sample $sample_id..."

    # Detect matching input files
    R1_L001=$(ls *${sample_id}*_L001_R1_001.fastq 2>/dev/null)
    R1_L002=$(ls *${sample_id}*_L002_R1_001.fastq 2>/dev/null)
    R2_L001=$(ls *${sample_id}*_L001_R2_001.fastq 2>/dev/null)
    R2_L002=$(ls *${sample_id}*_L002_R2_001.fastq 2>/dev/null)

    # Check all 4 files exist
    if [[ -f "$R1_L001" && -f "$R1_L002" && -f "$R2_L001" && -f "$R2_L002" ]]; then
        echo "📎 Merging R1 lanes to concat/${sample_id}_R1_combined.fastq"
        cat "$R1_L001" "$R1_L002" > "concat/${sample_id}_R1_combined.fastq"

        echo "📎 Merging R2 lanes to concat/${sample_id}_R2_combined.fastq"
        cat "$R2_L001" "$R2_L002" > "concat/${sample_id}_R2_combined.fastq"

        echo "✅ Done with sample $sample_id"
    else
        echo "❌ Missing files for $sample_id — skipping..."
    fi
done

echo "🎉 All lane merging completed and saved to 'concat/'"

```

#### Concatenation Output:
Now, after combining the lanes for each sample ID, we decreased the number of FastQ files from 52 to 26.
For example, for sample **2712**, after concatenation:

The original 4 files:
  - `50_L16_2712_S76_L001_R1_001.fastq`
  - `50_L16_2712_S76_L002_R1_001.fastq`
  - `50_L16_2712_S76_L001_R2_001.fastq`
  - `50_L16_2712_S76_L002_R2_001.fastq`
  
were merged into **2 combined files**:
- `concat/2712_R1_combined.fastq` → contains all Read 1 (R1) sequences from both lanes
- `concat/2712_R2_combined.fastq` → contains all Read 2 (R2) sequences from both lanes



### <u>Quality improvement (Using Trimmomatic)</u>

**Trimmomatic** is a widely used tool for improving the quality of sequencing reads by removing adapters and trimming low-quality bases. It is especially designed for Illumina paired-end and single-end data. Trimmomatic helps ensure that only high-quality data is passed to downstream analysis steps like alignment and quantification.  

> 📌 Source: [Bolger et al. 2014, Bioinformatics](https://academic.oup.com/bioinformatics/article/30/15/2114/2390096)

---

#### Application in our pipeline

After concatenating lanes, we had **26 FASTQ files** (13 samples × 2 files each: R1 and R2). We applied Trimmomatic to these files to:
- Remove adapter sequences (using the **TruSeq3-PE.fa** adapter file)
- Trim low-quality bases from the start and end of reads
- Apply a sliding window to cut reads where quality dropped
- Discard reads shorter than 36 bases

We ran Trimmomatic in **paired-end mode**, which is essential for maintaining read pairing required by most aligners.

---

#### Parameters used
- `ILLUMINACLIP:TruSeq3-PE.fa:2:30:10` → Remove adapter sequences (2 mismatches, palindrome clip threshold 30, simple clip threshold 10)
- `LEADING:3` → Remove low-quality bases from start (Q < 3)
- `TRAILING:3` → Remove low-quality bases from end (Q < 3)
- `SLIDINGWINDOW:4:15` → Cut when 4-base window average Q < 15
- `MINLEN:36` → Discard reads < 36 bases after trimming

---
We used the following script: `run_trimmomatic.sh`. Make sure that it is in the same directory as the 26 combined FastQ files

```bash
#!/bin/bash

# Loop through sample IDs 2712 to 2724
for sample_id in {2712..2724}; do
    echo "🔧 Running Trimmomatic on sample $sample_id..."

    # Check if both input files exist
    if [[ -f "${sample_id}_R1_combined.fastq" && -f "${sample_id}_R2_combined.fastq" ]]; then
        docker run -v "$PWD":/data -w /data quay.io/biocontainers/trimmomatic:0.39--hdfd78af_2 \
        trimmomatic PE -threads 8 -phred33 \
        ${sample_id}_R1_combined.fastq ${sample_id}_R2_combined.fastq \
        ${sample_id}_R1_paired_trimmed.fastq ${sample_id}_R1_unpaired_trimmed.fastq \
        ${sample_id}_R2_paired_trimmed.fastq ${sample_id}_R2_unpaired_trimmed.fastq \
        ILLUMINACLIP:TruSeq3-PE.fa:2:30:10 \
        LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36

        echo "✅ Finished $sample_id"
    else
        echo "❌ Skipping $sample_id — input FASTQ files not found"
    fi
done

echo "🎉 All samples trimmed and saved in the current directory"


```

#### Example output for sample 2712

Input files:
- `2712_R1_combined.fastq`
- `2712_R2_combined.fastq`

Output files generated:
- `2712_R1_paired_trimmed.fastq`
- `2712_R1_unpaired_trimmed.fastq`
- `2712_R2_paired_trimmed.fastq`
- `2712_R2_unpaired_trimmed.fastq`

The paired files were used for alignment, while unpaired reads were kept for potential secondary analysis.

---

**Note:**
- We used the **TruSeq3-PE.fa** adapter file, which is standard for Illumina paired-end libraries.
- The script was executed via **Docker** for a controlled and reproducible environment.
- Make sure the adapter file (`TruSeq3-PE.fa`) is present in the working directory before running Trimmomatic.

---

#### How to obtain TruSeq3-PE.fa from Bash

If you don't have the adapter file, download it directly:
```bash
wget https://github.com/timflutre/trimmomatic/raw/master/adapters/TruSeq3-PE.fa
```


### Quality assessment using FastQC

We compared `2712_R1_paired_trimmed.fastq` to `2712_R1_combined.fastq` to evaluate how Trimmomatic improved data quality.  

**FastQC** is a standard tool for assessing the quality of sequencing data, including per-base quality, sequence length, and the presence of overrepresented sequences.

---

#### Per base sequence quality

The `2712_R1_paired_trimmed.fastq` showed slightly better per-base sequence quality compared to `2712_R1_combined.fastq`, with cleaner and more consistent quality scores across the length of the read.

| Combined (before trimming) | Paired (after trimming) |
|---------------------------|------------------------|
| ![Combined Quality](Screenshots/image1.png) | ![Paired Quality](Screenshots/image2.png) |

---

#### Sequence length distribution

Both files showed consistent sequence lengths, but trimming ensured reads in the paired file were uniform and high-confidence. The unpaired and low-quality reads were excluded, which is reflected in the cleaner length distribution.

| Combined (before trimming) | Paired (after trimming) |
|---------------------------|------------------------|
| ![Combined Length](Screenshots/image3.png) | ![Paired Length](Screenshots/image4.png) |

---

#### Overrepresented sequences

There was a clear improvement in overrepresented sequences:
- Combined: 151,770 occurrences (0.335%)
- Paired: 64,021 occurrences (0.146%)

This demonstrates Trimmomatic's role in reducing redundant or problematic sequences.


---

The `2712_R1_paired_trimmed.fastq` was of higher quality than the non-trimmed file, showing improvements in per-base quality, sequence length uniformity, and reduction of overrepresented sequences, all confirming the positive impact of Trimmomatic.







### <u>Alignment using HISAT2 </u>

**HISAT2** is a fast and sensitive alignment program designed for mapping next-generation sequencing reads (especially RNA-Seq reads) to a reference genome. HISAT2 uses a graph-based FM index to efficiently handle large genomes and complex transcriptomes, including spliced alignments typical of RNA-Seq data.

**Sources**:
- [HISAT2 official page - Daehwan Kim et al.](https://daehwankimlab.github.io/hisat2/)
- [HISAT2 paper - Nature Methods 2015](https://www.nature.com/articles/nmeth.3317)

---

#### Input and output files

For each sample, HISAT2 takes:
- A paired-end FASTQ file set:
  - Example: `2712_R1_paired_trimmed.fastq` and `2712_R2_paired_trimmed.fastq`
- A pre-built reference genome index (we used GRCh38)

It produces:
- A sorted and indexed BAM file (example: `2712_sorted.bam`) containing the alignment information.

We aligned the reads to the **GRCh38 reference genome** which can be downloaded from:  
[GRCh38 primary assembly (Ensembl)](https://ftp.ensembl.org/pub/release-114/fasta/homo_sapiens/dna/)
Make sure to have the GRch38 file in the same directory as the trimmed FastQ files that we want to perform the alignment on.

---

#### Parameters used
- `-p 4` → Use 4 threads for alignment (depends on your machine capability)
- `--rna-strandness R` → Specifies the library type as reverse-stranded (common for Illumina TruSeq libraries)
- `-x` → The prefix of the HISAT2 index files
- `-1`, `-2` → Input FASTQ files for R1 and R2
- `samtools sort` → Sorts the aligned reads for downstream use
- `samtools index` → Generates a BAM index file





We used the following Bash script (`run_hisat2.sh`):

```bash
#!/bin/bash

# Set input directory explicitly
INPUT_DIR="/mnt/d/MyProject/concat/Paired"

# HISAT2 index prefix
HISAT2_INDEX="${INPUT_DIR}/grch38/genome"

# Number of threads
HISAT2_THREADS=4
SAMTOOLS_THREADS=2

# Loop over sample IDs
for SAMPLE_ID in {2713..2724}
do
    echo "Processing sample ${SAMPLE_ID}..."

    R1="${INPUT_DIR}/${SAMPLE_ID}_R1_paired_trimmed.fastq"
    R2="${INPUT_DIR}/${SAMPLE_ID}_R2_paired_trimmed.fastq"
    BAM="${INPUT_DIR}/${SAMPLE_ID}_sorted.bam"
    LOG="${INPUT_DIR}/${SAMPLE_ID}_hisat2.log"

    hisat2 -p ${HISAT2_THREADS} \
      --rna-strandness R \
      -x ${HISAT2_INDEX} \
      -1 ${R1} \
      -2 ${R2} \
      2> ${LOG} | \
    samtools sort -@ ${SAMTOOLS_THREADS} -o ${BAM}

    samtools index ${BAM}

    echo "Sample ${SAMPLE_ID} done."
done

echo "All samples processed."
```
As output, we got 13 BAM files that will be used to extract from each a feature count matrix




### <u>Feature Count Matrix </u>

A **feature count matrix** is a table where:
- Each **row** represents a feature (typically a gene or transcript).
- Each **column** represents a sample.
- Each **cell** contains the number of reads assigned to that feature in that sample.

This matrix will be the input for differential gene expression.

**Example (simplified):**
| Gene ID | Sample_2712 | Sample_2713 | Sample_2714 |
|----------|-------------|-------------|-------------|
| ENSG000001 | 12345 | 6789 | 1011 |
| ENSG000002 | 2222 | 3333 | 4444 |

---

#### Inputs required

- **BAM files:** The aligned, sorted files produced by HISAT2 for each sample.
- **GTF file:** An annotation file describing genomic features and their coordinates.  
  We used: `Homo_sapiens.GRCh38.114.gtf`  
  ➡ Version 114 corresponds to Ensembl release **April 2023**  
  **Source:** [Ensembl Release 114](https://www.ensembl.org/info/website/archives/assembly.html)

---

#### Parameters explained
- `-T 4` → Use 4 threads
- `-p` → Expect paired-end reads
- `-s 2` → Reverse stranded (matches our library prep: R2 = transcript strand)
  | Option | Meaning |
  |---------|---------|
  | `--rna-strandness S0` | Unstranded — reads could map to either strand |
  | `--rna-strandness S1` | Forward stranded — R1 matches transcript (coding) strand |
  | `--rna-strandness S2` | Reverse stranded — R2 matches transcript (coding) strand |

- `-a` → Path to GTF annotation file
- `-o` → Output file name

---

---

#### Strandness testing on 2712: S0 vs S1 vs S2

We tested all three HISAT2 strandness options on sample **2712**. The table below shows the assigned read counts and the percentage of reads assigned to features. Each strandness links to its detailed count summary file.

| Strandness | Assigned reads | Assigned (%) | Notes |
|------------|----------------|--------------|-------|
| [S0 (unstranded)](SummaryFiles/counts_S0.txt.summary) | 69,763,060 | 70.8% | Decent, no strand specificity |
| [S1 (R1 = transcript strand)](SummaryFiles/counts_S1.txt.summary) | 41,151,79 | 30.3% | Poor match to library orientation |
| [S2 (R2 = transcript strand)](SummaryFiles/counts_S2.txt.summary) | 72,519,884 | 73.5% | Best match, reverse-stranded protocol |


How the percentage was calculated

The **Assigned (%)** was computed using: Assigned % = (Assigned reads / Total considered reads) × 100

We concluded that S2 was the one parameter best matching for our data that is reverse stranded (the way it was read during Next Generation Sequencing)


---


```bash
#!/bin/bash

INPUT_DIR="/mnt/d/MyProject/concat/Paired"
GTF="${INPUT_DIR}/Homo_sapiens.GRCh38.114.gtf"
THREADS=4

for SAMPLE_ID in {2713..2724}
do
    BAM="${INPUT_DIR}/${SAMPLE_ID}_sorted.bam"

    if [ -f "${BAM}" ]; then
        echo "Processing ${BAM}..."

        featureCounts -T ${THREADS} \
                      -p \
                      -s 2 \
                      -a ${GTF} \
                      -o "${INPUT_DIR}/${SAMPLE_ID}_counts.txt" \
                      ${BAM}

        echo "${BAM} done."
    else
        echo "⚠ ${BAM} not found, skipping."
    fi
done

echo "✅ All specified BAM files processed."


```

#### Combining multiple Feature count matrices into one output CSV file
We have got from the previous analyses 13 Text files, each one for a sample and its number of reads per gene. Now we will combine all the samples and their reads into one feature count matrix using this script down:

``` bash
# Extract GeneID column
awk 'BEGIN{OFS=","} !/^#/ {print $1}' 2712_counts.txt > col_geneid.csv

# Extract each sample's count column
for SAMPLE_ID in {2712..2724}
do
    echo "Processing ${SAMPLE_ID}..."
    awk 'BEGIN{OFS=","} !/^#/ {print $7}' ${SAMPLE_ID}_counts.txt > col_${SAMPLE_ID}.csv
done

# Combine all columns
paste -d ',' col_geneid.csv col_2712.csv col_2713.csv col_2714.csv col_2715.csv col_2716.csv col_2717.csv col_2718.csv col_2719.csv col_2720.csv col_2721.csv col_2722.csv col_2723.csv col_2724.csv > combined_counts.csv

# Add header
HEADER="GeneID,Sample_2712,Sample_2713,Sample_2714,Sample_2715,Sample_2716,Sample_2717,Sample_2718,Sample_2719,Sample_2720,Sample_2721,Sample_2722,Sample_2723,Sample_2724"
echo "${HEADER}" > tmp_header.csv
cat tmp_header.csv combined_counts.csv > tmp_final.csv
mv tmp_final.csv combined_counts.csv
rm tmp_header.csv col_*.csv col_geneid.csv

```
#### We got one final CSV output: [combined_counts.csv](Scripts/combined_counts.csv)
Example of combined count matrix (first 10 genes):

### Example of combined count matrix (first few genes)

| GeneID            | Sample_2712     | Sample_2713                                     | Sample_2714                                     |
|-------------------|-----------------|-------------------------------------------------|-------------------------------------------------|
| Geneid             | 2712_sorted.bam | 2713_sorted.bam  | 2714_sorted.bam  |
| ENSG00000142611     | 14              | 18                                              | 32                                              |
| ENSG00000284616     | 0               | 0                                               | 0                                               |
| ENSG00000157911     | 1231            | 1989                                            | 1417                                            |
| ENSG00000260972     | 0               | 0                                               | 0                                               |







---


### Metadata:






## Tools & Versions
| Tool | Version | Source |
|-------|---------|--------|
| FastQC | [X.X.X] | [Link](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) |
| Trimmomatic | [X.X] | [Link](http://www.usadellab.org/cms/?page=trimmomatic) |
| STAR | [X.X.X] | [Link](https://github.com/alexdobin/STAR) |
| featureCounts | [X.X.X] | [Link](http://bioinf.wehi.edu.au/featureCounts/) |
| R | [X.X.X] | [Link](https://www.r-project.or)

