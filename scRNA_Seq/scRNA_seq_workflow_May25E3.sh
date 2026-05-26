#!/bin/bash
set -euo pipefail

###############################################################################
# LOG FILE
###############################################################################

mkdir -p logs

LOGFILE="$(pwd)/logs/scRNAseq_pipeline.log"

exec > >(tee -i "${LOGFILE}")
exec 2>&1

START_TIME=$(date +%s)

echo "========================================================="
echo "scRNA-seq PIPELINE LOG"
echo "Started: $(date)"
echo "========================================================="

###############################################################################
# scRNA-seq Workflow, By Jayanthi. J
#
# Workflow:
#   1. FASTQ quality control using FastQC
#   2. Cell Ranger multi pipeline
#   3. CellBender ambient RNA correction
#   4. Seurat downstream analysis
#
# Date: 25/05/2026
###############################################################################

###############################################################################
# IMPORTANT NOTE
#
# Keep all FASTQ files in standard Illumina naming format.
#
# Example:
#   SampleName_S1_L001_R1_001.fastq.gz
#   SampleName_S1_L001_R2_001.fastq.gz
#
# Incorrect FASTQ naming may cause Cell Ranger to fail.
###############################################################################

###############################################################################
# REQUIRED INPUT FILES
#
# 1. FASTQ files
#
# 2. Workflow shell script
#       workflow.sh
#
# 3. Seurat downstream analysis script
#       01_scRNA_seq_analysis_may16.R
#
# 4. Cell Ranger configuration file
#       config.csv
#
# 5. Cell Ranger reference transcriptome
#       /home/hbp/Softwares/refdata-gex-GRCh38-2024-A/
#
# 6. Probe set CSV
#       /home/hbp/Softwares/
#       Chromium_Human_Transcriptome_Probe_Set_v1.1.0_GRCh38-2024-A.csv
###############################################################################

###############################################################################
# SOFTWARE PATHS
###############################################################################

CELLRANGER="/home/hbp/Softwares/cellranger-9.0.1/bin/cellranger"

###############################################################################
# DOCKER IMAGES
###############################################################################

CELLBENDER_IMAGE="us.gcr.io/broad-dsde-methods/cellbender:latest"

SEURAT_IMAGE="jaya1786/scrna-seurat:1.9"

###############################################################################
# INPUT FILES AND DIRECTORIES
###############################################################################

# FASTQ directory
FASTQ_DIR="/media/hbp/Expansion/QC/RAW_Data/S2"

# Cell Ranger config CSV
CONFIG_CSV="/home/hbp/Softwares/config.csv"

# Cell Ranger reference transcriptome
REFERENCE="/home/hbp/Softwares/refdata-gex-GRCh38-2024-A/"

# Probe set CSV
PROBESET="/home/hbp/Softwares/Chromium_Human_Transcriptome_Probe_Set_v1.1.0_GRCh38-2024-A.csv"

# Seurat analysis script
SEURAT_SCRIPT="01_scRNA_seq_analysis_may16.R"

###############################################################################
# WORKING DIRECTORY
###############################################################################

WORKDIR=$(pwd)

echo "========================================================="
echo "WORKING DIRECTORY"
echo "========================================================="

echo "${WORKDIR}"

###############################################################################
# SOFTWARE VERSION INFORMATION
###############################################################################

echo "========================================================="
echo "SOFTWARE VERSIONS"
echo "========================================================="

echo "Cell Ranger:"
"${CELLRANGER}" --version

echo "Docker:"
docker --version

echo "FastQC:"
fastqc --version

echo "========================================================="

###############################################################################
# INPUT VALIDATION
###############################################################################

echo "========================================================="
echo "CHECKING INPUT FILES"
echo "========================================================="

# Check FASTQ directory
if [ ! -d "${FASTQ_DIR}" ]; then
    echo "ERROR: FASTQ directory not found"
    echo "${FASTQ_DIR}"
    exit 1
fi

# Check FASTQ files
FASTQ_COUNT=$(find "${FASTQ_DIR}" -name "*.fastq.gz" | wc -l)

if [ "${FASTQ_COUNT}" -eq 0 ]; then
    echo "ERROR: No FASTQ files found"
    exit 1
fi

echo "FASTQ files detected: ${FASTQ_COUNT}"

# Check config CSV
if [ ! -f "${CONFIG_CSV}" ]; then
    echo "ERROR: config.csv not found"
    exit 1
fi

echo "config.csv found"

# Check Seurat script
if [ ! -f "${SEURAT_SCRIPT}" ]; then
    echo "ERROR: Seurat script not found"
    exit 1
fi

echo "Seurat script found"

# Check reference
if [ ! -d "${REFERENCE}" ]; then
    echo "ERROR: Cell Ranger reference not found"
    exit 1
fi

echo "Cell Ranger reference found"

# Check probe set
if [ ! -f "${PROBESET}" ]; then
    echo "ERROR: Probe set CSV not found"
    exit 1
fi

echo "Probe set CSV found"

# Check Cell Ranger executable
if [ ! -x "${CELLRANGER}" ]; then
    echo "ERROR: Cell Ranger executable not found"
    exit 1
fi

echo "Cell Ranger executable found"

# Check Docker
if ! command -v docker &> /dev/null
then
    echo "ERROR: Docker not found"
    exit 1
fi

echo "Docker found"

echo "========================================================="
echo "ALL INPUT FILES VERIFIED"
echo "========================================================="

###############################################################################
# OUTPUT DIRECTORIES
###############################################################################

CELLRANGER_ID="HF_Brain_166_S2"

CELLRANGER_OUT="${WORKDIR}/${CELLRANGER_ID}"

COUNT_DIR="${CELLRANGER_OUT}/outs/multi/count"

# Organized output folders
FASTQC_OUT="${WORKDIR}/01_FastQC"

CELLRANGER_RESULTS="${WORKDIR}/02_CellRanger"

CELLBENDER_RESULTS="${WORKDIR}/03_CellBender"

SEURAT_RESULTS="${WORKDIR}/04_Seurat"

mkdir -p "${FASTQC_OUT}"
mkdir -p "${CELLRANGER_RESULTS}"
mkdir -p "${CELLBENDER_RESULTS}"
mkdir -p "${SEURAT_RESULTS}"

###############################################################################
# STEP 1: FASTQC
###############################################################################

echo "========================================================="
echo "STEP 1: FASTQC"
echo "========================================================="

fastqc \
    "${FASTQ_DIR}"/*.fastq.gz \
    -o "${FASTQC_OUT}"

echo "FASTQC completed"

echo "FastQC results saved to:"
echo "${FASTQC_OUT}"

###############################################################################
# STEP 2: CELLRANGER MULTI
###############################################################################

echo "========================================================="
echo "STEP 2: CELLRANGER MULTI"
echo "========================================================="

"${CELLRANGER}" multi \
    --id "${CELLRANGER_ID}" \
    --csv "${CONFIG_CSV}" \
    --localmem 160

echo "Cell Ranger completed"

###############################################################################
# STEP 2.1: CELLRANGER QC METRICS
###############################################################################

echo "========================================================="
echo "STEP 2.1: CELLRANGER QC METRICS"
echo "========================================================="

METRICS_FILE="${CELLRANGER_OUT}/outs/per_sample_outs/${CELLRANGER_ID}/metrics_summary.csv"

OUTPUT_FILE="${WORKDIR}/cellranger_metrics.txt"

extract_metric () {

    grep "$1" "${METRICS_FILE}" | head -1 | \
    python3 -c "
import csv, sys
row = next(csv.reader(sys.stdin))
print(row[-1])
"
}

{
echo "================================================="
echo "CELLRANGER QC SUMMARY"
echo "================================================="

metrics=(
"Cells"
"Median UMI counts per cell"
"Median genes per cell"
"Total genes detected"
"Mean reads per cell"
"Confidently mapped reads in cells"
"Sequencing saturation"
"Valid UMIs"
"Valid barcodes"
"Q30 RNA read"
"Q30 UMI"
"Q30 barcodes"
"Reads mapped to probe set"
"Reads confidently mapped to probe set"
"Reads half-mapped to probe set"
"Reads split-mapped to probe set"
)

for metric in "${metrics[@]}"
do
    echo "${metric}: $(extract_metric "$metric")"
done

} > "${OUTPUT_FILE}"

echo "Metrics saved to:"
echo "${OUTPUT_FILE}"

###############################################################################
# ORGANIZE CELLRANGER OUTPUTS
###############################################################################

echo "========================================================="
echo "ORGANIZING CELLRANGER OUTPUTS"
echo "========================================================="

mv "${CELLRANGER_OUT}" "${CELLRANGER_RESULTS}/"

cp "${OUTPUT_FILE}" "${CELLRANGER_RESULTS}/"

COUNT_DIR="${CELLRANGER_RESULTS}/${CELLRANGER_ID}/outs/multi/count"

echo "Cell Ranger outputs saved to:"
echo "${CELLRANGER_RESULTS}"

###############################################################################
# STEP 3: CELLBENDER
###############################################################################

echo "========================================================="
echo "STEP 3: CELLBENDER"
echo "========================================================="

docker run --rm -it \
    -v "${COUNT_DIR}:/data" \
    -v "${CELLBENDER_RESULTS}:/output" \
    "${CELLBENDER_IMAGE}" \
    cellbender remove-background \
    --input /data/raw_feature_bc_matrix.h5 \
    --output /output/cellbender_output_filtered.h5 \
    --expected-cells 7000 \
    --low-count-threshold 20

echo "CellBender completed"

echo "CellBender outputs saved to:"
echo "${CELLBENDER_RESULTS}"

###############################################################################
# STEP 4: SEURAT ANALYSIS
###############################################################################

echo "========================================================="
echo "STEP 4: SEURAT ANALYSIS"
echo "========================================================="

# Copy Seurat script
cp "${SEURAT_SCRIPT}" "${SEURAT_RESULTS}/"

# Copy CellBender output
cp "${CELLBENDER_RESULTS}/cellbender_output_filtered.h5" \
   "${SEURAT_RESULTS}/"

docker run --rm -it \
    -v "${SEURAT_RESULTS}:/work" \
    -w /work \
    "${SEURAT_IMAGE}" \
    Rscript "${SEURAT_SCRIPT}"

echo "Seurat analysis completed"

echo "Seurat outputs saved to:"
echo "${SEURAT_RESULTS}"

###############################################################################
# FINAL OUTPUT STRUCTURE
###############################################################################

echo "========================================================="
echo "FINAL OUTPUT STRUCTURE"
echo "========================================================="

echo "01_FastQC/"
echo "02_CellRanger/"
echo "03_CellBender/"
echo "04_Seurat/"
echo "logs/"

###############################################################################
# OUTPUT DIRECTORY TREE
###############################################################################

echo "========================================================="
echo "OUTPUT DIRECTORY TREE"
echo "========================================================="

find "${WORKDIR}" -maxdepth 2

###############################################################################
# PIPELINE COMPLETION
###############################################################################

END_TIME=$(date +%s)

RUNTIME=$((END_TIME - START_TIME))

echo "========================================================="
echo "WORKFLOW COMPLETED SUCCESSFULLY"
echo "========================================================="

echo "PIPELINE FINISHED"
echo "Completed: $(date)"

echo "Total runtime: ${RUNTIME} seconds"

echo "Log file saved to:"
echo "${LOGFILE}"

echo "========================================================="
