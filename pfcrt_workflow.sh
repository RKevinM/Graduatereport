#!/bin/bash

###############################################################################
# P. falciparum Whole Genome QC and Variant Calling Workflow
# Project: Loss of Pfcrt mutation analysis over time
# Strains: 3D7 (CQ-sensitive) vs Dd2 (CQ-resistant)
###############################################################################

set -e  # Exit on error
set -u  # Exit on undefined variable

# Color codes for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

echo -e "${GREEN}=== P. falciparum Pfcrt Analysis Pipeline ===${NC}"
echo "Started: $(date)"

###############################################################################
# SECTION 1: DIRECTORY SETUP
###############################################################################

echo -e "\n${YELLOW}[1/10] Setting up directories...${NC}"

BASE_DIR="${HOME}/pfcrt_analysis"
RAW_DATA="${BASE_DIR}/raw_data"
QC_RAW="${BASE_DIR}/qc_raw"
TRIMMED="${BASE_DIR}/trimmed_data"
QC_TRIMMED="${BASE_DIR}/qc_trimmed"
ALIGNED="${BASE_DIR}/aligned"
VARIANTS="${BASE_DIR}/variants"
REPORTS="${BASE_DIR}/reports"
REFERENCE="${BASE_DIR}/reference"

mkdir -p "${RAW_DATA}" "${QC_RAW}" "${TRIMMED}" "${QC_TRIMMED}" \
         "${ALIGNED}" "${VARIANTS}" "${REPORTS}" "${REFERENCE}"

cd "${BASE_DIR}"

###############################################################################
# SECTION 2: INSTALL REQUIRED TOOLS (if not already installed)
###############################################################################

echo -e "\n${YELLOW}[2/10] Checking/Installing required tools...${NC}"

# Check if Homebrew is installed
if ! command -v brew &> /dev/null; then
    echo "Homebrew not found. Installing..."
    /bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
fi

# Install tools via Homebrew if not present
tools=("sra-tools" "fastqc" "bwa" "samtools" "bcftools" "multiqc")
for tool in "${tools[@]}"; do
    if ! brew list "$tool" &>/dev/null; then
        echo "Installing $tool..."
        brew install "$tool"
    else
        echo "$tool already installed"
    fi
done

# Install fastp
if ! command -v fastp &> /dev/null; then
    echo "Installing fastp..."
    brew install fastp
fi

###############################################################################
# SECTION 3: DOWNLOAD REFERENCE GENOME
###############################################################################

echo -e "\n${YELLOW}[3/10] Downloading P. falciparum 3D7 reference genome...${NC}"

cd "${REFERENCE}"

if [ ! -f "PlasmoDB-70_Pfalciparum3D7_Genome.fasta" ]; then
    echo "Downloading reference genome from PlasmoDB..."
    # Using the official 3D7 reference
    curl -o Pf3D7_reference.fasta "https://plasmodb.org/common/downloads/release-70/Pfalciparum3D7/fasta/data/PlasmoDB-70_Pfalciparum3D7_Genome.fasta"
    
    # Index the reference genome
    echo "Indexing reference genome..."
    bwa index Pf3D7_reference.fasta
    samtools faidx Pf3D7_reference.fasta
else
    echo "Reference genome already downloaded"
fi

###############################################################################
# SECTION 4: DOWNLOAD SEQUENCING DATA
###############################################################################

echo -e "\n${YELLOW}[4/10] Downloading sequencing data from SRA...${NC}"

cd "${RAW_DATA}"

# Example SRA accessions (you can replace these with actual recent isolates)
# For demonstration, I'll use publicly available accessions
# You should replace these with actual recent CQ-resistant and CQ-sensitive strains

echo "Downloading 3D7 (CQ-sensitive) data..."
# Example: SRR accession for 3D7
SRA_3D7="SRR1966023"  # Replace with actual accession

if [ ! -f "3D7_1.fastq.gz" ]; then
    echo "Downloading ${SRA_3D7}..."
    fastq-dump --split-files --gzip "${SRA_3D7}"
    mv "${SRA_3D7}_1.fastq.gz" 3D7_1.fastq.gz
    mv "${SRA_3D7}_2.fastq.gz" 3D7_2.fastq.gz
fi

echo "Downloading Dd2 (CQ-resistant) data..."
# Example: SRR accession for Dd2 or similar CQ-resistant strain
SRA_DD2="SRR1966024"  # Replace with actual accession

if [ ! -f "Dd2_1.fastq.gz" ]; then
    echo "Downloading ${SRA_DD2}..."
    fastq-dump --split-files --gzip "${SRA_DD2}"
    mv "${SRA_DD2}_1.fastq.gz" Dd2_1.fastq.gz
    mv "${SRA_DD2}_2.fastq.gz" Dd2_2.fastq.gz
fi

###############################################################################
# SECTION 5: RAW DATA QUALITY CONTROL
###############################################################################

echo -e "\n${YELLOW}[5/10] Running FastQC on raw reads...${NC}"

cd "${RAW_DATA}"
fastqc -t 4 -o "${QC_RAW}" *.fastq.gz

echo "Raw data FastQC complete. Reports saved to ${QC_RAW}"

###############################################################################
# SECTION 6: READ TRIMMING AND FILTERING
###############################################################################

echo -e "\n${YELLOW}[6/10] Trimming reads with fastp...${NC}"

# Process 3D7 strain
echo "Processing 3D7..."
fastp \
    -i "${RAW_DATA}/3D7_1.fastq.gz" \
    -I "${RAW_DATA}/3D7_2.fastq.gz" \
    -o "${TRIMMED}/3D7_trimmed_1.fastq.gz" \
    -O "${TRIMMED}/3D7_trimmed_2.fastq.gz" \
    --detect_adapter_for_pe \
    --cut_front \
    --cut_tail \
    --cut_window_size 4 \
    --cut_mean_quality 20 \
    --qualified_quality_phred 20 \
    --unqualified_percent_limit 40 \
    --n_base_limit 5 \
    --length_required 36 \
    --thread 4 \
    --html "${REPORTS}/3D7_fastp_report.html" \
    --json "${REPORTS}/3D7_fastp_report.json"

# Process Dd2 strain
echo "Processing Dd2..."
fastp \
    -i "${RAW_DATA}/Dd2_1.fastq.gz" \
    -I "${RAW_DATA}/Dd2_2.fastq.gz" \
    -o "${TRIMMED}/Dd2_trimmed_1.fastq.gz" \
    -O "${TRIMMED}/Dd2_trimmed_2.fastq.gz" \
    --detect_adapter_for_pe \
    --cut_front \
    --cut_tail \
    --cut_window_size 4 \
    --cut_mean_quality 20 \
    --qualified_quality_phred 20 \
    --unqualified_percent_limit 40 \
    --n_base_limit 5 \
    --length_required 36 \
    --thread 4 \
    --html "${REPORTS}/Dd2_fastp_report.html" \
    --json "${REPORTS}/Dd2_fastp_report.json"

echo "Trimming complete. Reports saved to ${REPORTS}"

###############################################################################
# SECTION 7: POST-TRIMMING QUALITY CONTROL
###############################################################################

echo -e "\n${YELLOW}[7/10] Running FastQC on trimmed reads...${NC}"

cd "${TRIMMED}"
fastqc -t 4 -o "${QC_TRIMMED}" *.fastq.gz

echo "Trimmed data FastQC complete. Reports saved to ${QC_TRIMMED}"

###############################################################################
# SECTION 8: READ ALIGNMENT TO REFERENCE
###############################################################################

echo -e "\n${YELLOW}[8/10] Aligning reads to reference genome...${NC}"

REFERENCE_FASTA="${REFERENCE}/Pf3D7_reference.fasta"

# Align 3D7
echo "Aligning 3D7 reads..."
bwa mem -t 4 -R '@RG\tID:3D7\tSM:3D7\tPL:ILLUMINA' \
    "${REFERENCE_FASTA}" \
    "${TRIMMED}/3D7_trimmed_1.fastq.gz" \
    "${TRIMMED}/3D7_trimmed_2.fastq.gz" \
    > "${ALIGNED}/3D7.sam"

echo "Converting 3D7 SAM to BAM..."
samtools view -@ 4 -bS "${ALIGNED}/3D7.sam" > "${ALIGNED}/3D7.bam"
samtools sort -@ 4 "${ALIGNED}/3D7.bam" -o "${ALIGNED}/3D7.sorted.bam"
samtools index "${ALIGNED}/3D7.sorted.bam"
rm "${ALIGNED}/3D7.sam" "${ALIGNED}/3D7.bam"

# Align Dd2
echo "Aligning Dd2 reads..."
bwa mem -t 4 -R '@RG\tID:Dd2\tSM:Dd2\tPL:ILLUMINA' \
    "${REFERENCE_FASTA}" \
    "${TRIMMED}/Dd2_trimmed_1.fastq.gz" \
    "${TRIMMED}/Dd2_trimmed_2.fastq.gz" \
    > "${ALIGNED}/Dd2.sam"

echo "Converting Dd2 SAM to BAM..."
samtools view -@ 4 -bS "${ALIGNED}/Dd2.sam" > "${ALIGNED}/Dd2.bam"
samtools sort -@ 4 "${ALIGNED}/Dd2.bam" -o "${ALIGNED}/Dd2.sorted.bam"
samtools index "${ALIGNED}/Dd2.sorted.bam"
rm "${ALIGNED}/Dd2.sam" "${ALIGNED}/Dd2.bam"

# Generate alignment statistics
echo "Generating alignment statistics..."
samtools flagstat "${ALIGNED}/3D7.sorted.bam" > "${REPORTS}/3D7_alignment_stats.txt"
samtools flagstat "${ALIGNED}/Dd2.sorted.bam" > "${REPORTS}/Dd2_alignment_stats.txt"

###############################################################################
# SECTION 9: VARIANT CALLING
###############################################################################

echo -e "\n${YELLOW}[9/10] Calling variants...${NC}"

# Call variants for 3D7
echo "Calling variants for 3D7..."
bcftools mpileup -f "${REFERENCE_FASTA}" \
    -Ou "${ALIGNED}/3D7.sorted.bam" | \
    bcftools call -mv -Oz \
    -o "${VARIANTS}/3D7.vcf.gz"

bcftools index "${VARIANTS}/3D7.vcf.gz"

# Call variants for Dd2
echo "Calling variants for Dd2..."
bcftools mpileup -f "${REFERENCE_FASTA}" \
    -Ou "${ALIGNED}/Dd2.sorted.bam" | \
    bcftools call -mv -Oz \
    -o "${VARIANTS}/Dd2.vcf.gz"

bcftools index "${VARIANTS}/Dd2.vcf.gz"

# Extract PfCRT region (Chromosome 7, gene PF3D7_0709000)
echo "Extracting PfCRT variants..."

# PfCRT is located on chromosome 7 (Pf3D7_07_v3), position ~403,000-406,000
bcftools view -r Pf3D7_07_v3:403000-406000 "${VARIANTS}/3D7.vcf.gz" \
    > "${VARIANTS}/3D7_pfcrt.vcf"

bcftools view -r Pf3D7_07_v3:403000-406000 "${VARIANTS}/Dd2.vcf.gz" \
    > "${VARIANTS}/Dd2_pfcrt.vcf"

###############################################################################
# SECTION 10: GENERATE MULTIQC REPORT
###############################################################################

echo -e "\n${YELLOW}[10/10] Generating MultiQC summary report...${NC}"

cd "${BASE_DIR}"

# Install MultiQC if not present
if ! command -v multiqc &> /dev/null; then
    pip3 install multiqc --break-system-packages
fi

multiqc . -o "${REPORTS}" -n complete_analysis_report

###############################################################################
# SUMMARY
###############################################################################

echo -e "\n${GREEN}=== Pipeline Complete! ===${NC}"
echo "Completed: $(date)"
echo ""
echo "Summary of outputs:"
echo "  • Raw data QC:         ${QC_RAW}"
echo "  • Trimmed data QC:     ${QC_TRIMMED}"
echo "  • Alignment files:     ${ALIGNED}"
echo "  • Variant calls:       ${VARIANTS}"
echo "  • All reports:         ${REPORTS}"
echo ""
echo "Key files for your PowerPoint:"
echo "  1. FastQC reports (before/after trimming)"
echo "  2. ${REPORTS}/3D7_fastp_report.html"
echo "  3. ${REPORTS}/Dd2_fastp_report.html"
echo "  4. ${REPORTS}/complete_analysis_report.html"
echo "  5. ${VARIANTS}/3D7_pfcrt.vcf"
echo "  6. ${VARIANTS}/Dd2_pfcrt.vcf"
echo ""
echo -e "${YELLOW}Next step: Extract and compare K76T mutation status!${NC}"
