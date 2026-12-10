#!/bin/bash
# Captus remapping: combines paired reads as single-end (pair info stripped)
# MODIFIED: Added -c option for clade association, fixed .gz extensions

set -u
set -o pipefail

unset _JAVA_OPTIONS 2>/dev/null || true

EXTRACT_DIR=""
READS_DIR=""
OUTPUT_DIR="03b_remapping_reads"
SEQ_TYPE=""
THREADS=4
ALLELE_FREQ=0.15
READ_DEPTH=10
ALLELE_COUNT=4
SAMPLE_LIST=""
DELETE_BAM=0
SKIP_LOCUS_FILES=0
CLADE_ASSOC_DIR=""

while getopts 'e:r:o:t:T:a:d:n:s:c:-:h' OPTION; do
    case "$OPTION" in
        e) EXTRACT_DIR="$OPTARG" ;;
        r) READS_DIR="$OPTARG" ;;
        o) OUTPUT_DIR="$OPTARG" ;;
        t) SEQ_TYPE="$OPTARG" ;;
        T) THREADS="$OPTARG" ;;
        a) ALLELE_FREQ="$OPTARG" ;;
        d) READ_DEPTH="$OPTARG" ;;
        n) ALLELE_COUNT="$OPTARG" ;;
        s) SAMPLE_LIST="$OPTARG" ;;
        c) CLADE_ASSOC_DIR="$OPTARG" ;;
        -) case "$OPTARG" in
               delete-bam)          DELETE_BAM=1 ;;
               combine-locus-files) SKIP_LOCUS_FILES=1 ;;
           esac ;;
        h|?) echo "Usage: $0 -e <markers> -r <reads> -t <type> -s <samples> [-c <clade_dir>]"; exit 0 ;;
    esac
done

[ -z "$EXTRACT_DIR" ] || [ -z "$READS_DIR" ] || [ -z "$SEQ_TYPE" ] || [ -z "$SAMPLE_LIST" ] && {
    echo "ERROR: -e, -r, -t, and -s are required"; exit 1
}

command -v bwa      &>/dev/null || { echo "ERROR: BWA not found"; exit 1; }
command -v samtools &>/dev/null || { echo "ERROR: samtools not found"; exit 1; }
command -v bcftools &>/dev/null || { echo "ERROR: bcftools not found"; exit 1; }

case "$SEQ_TYPE" in
    1) SUBFOLDER="01_coding_NUC" ;;
    2) SUBFOLDER="02_coding_PTD" ;;
    3) SUBFOLDER="03_coding_MIT" ;;
    4) SUBFOLDER="04_misc_DNA"   ;;
    5) SUBFOLDER="05_clusters"   ;;
    *) SUBFOLDER="type_${SEQ_TYPE}" ;;
esac

EXTRACT_DIR=$(cd "$EXTRACT_DIR" && pwd)
READS_DIR=$(cd "$READS_DIR" && pwd)
[[ "$OUTPUT_DIR" != /* ]] && OUTPUT_DIR="$(pwd)/$OUTPUT_DIR"
if [ -n "$CLADE_ASSOC_DIR" ]; then
    [[ "$CLADE_ASSOC_DIR" != /* ]] && CLADE_ASSOC_DIR="$(pwd)/$CLADE_ASSOC_DIR"
    mkdir -p "$CLADE_ASSOC_DIR"
fi

if [ ! -f "$SAMPLE_LIST" ]; then echo "ERROR: Sample list not found: $SAMPLE_LIST"; exit 1; fi
SAMPLES=($(cat "$SAMPLE_LIST" | tr -d '\r' | grep -v '^$'))

echo "========================================"
echo "Captus Remapping (Single-End): $SUBFOLDER"
echo "Output: $OUTPUT_DIR"
[ -n "$CLADE_ASSOC_DIR" ] && echo "Clade Association: $CLADE_ASSOC_DIR"
echo "Threads: $THREADS"
echo "========================================"
echo "Samples: ${#SAMPLES[@]}"
echo ""

# Find all read files for a sample (R1, R2, or single-end)
find_read_files() {
    local matches
    mapfile -t matches < <(find "$READS_DIR" -maxdepth 1 -name "${1}*.fastq" | sort)
    [ ${#matches[@]} -eq 0 ] && return 1
    printf '%s\n' "${matches[@]}"
}

build_sample_reference() {
    local target_sample=$1
    local out_ref=$2
    python3 - "$EXTRACT_DIR" "$target_sample" "$out_ref" << 'PY'
import sys, os

markers_dir = sys.argv[1]
sample_id = sys.argv[2]
output_path = sys.argv[3]
valid_extensions = ('.fna', '.fasta')

marker_files = [os.path.join(markers_dir, f) for f in os.listdir(markers_dir) 
                if f.endswith(valid_extensions)]

found_loci = 0

with open(output_path, 'w') as out_f:
    for filepath in sorted(marker_files):
        locus_name = os.path.splitext(os.path.basename(filepath))[0]
        
        with open(filepath, 'r') as f:
            content = f.read()
        
        entries = content.split('>')[1:]
        
        for entry in entries:
            lines = entry.strip().split('\n')
            if not lines:
                continue
            
            header = lines[0]
            sequence = ''.join(lines[1:])
            
            if sample_id not in header:
                continue
            
            # Only accept __00 (primary hit)
            if '__' in header:
                suffix = header.split('__')[1].split()[0]
                if suffix != '00':
                    continue
            
            out_f.write(f'>{locus_name}\n{sequence}\n')
            found_loci += 1
            break

sys.exit(0 if found_loci > 0 else 1)
PY
}

step_time() {
    local start=$1 end elapsed h m s
    end=$(date +%s)
    elapsed=$((end - start))
    h=$((elapsed/3600))
    m=$(((elapsed%3600)/60))
    s=$((elapsed%60))
    [ $h -gt 0 ] && echo "${h}h ${m}m ${s}s" || echo "${m}m ${s}s"
}

# Strip pair info from FASTQ headers (convert paired to single-end)
strip_pair_info() {
    # Read FASTQ, modify headers to remove pair info
    # Handles: @SEQ_ID 1:N:... -> @SEQ_ID, @SEQ_ID/1 -> @SEQ_ID
    awk 'NR%4==1 {
        # Remove /1 or /2 suffix
        gsub(/\/[12]$/, "", $1)
        # Replace " 1:" or " 2:" with " " in header (Illumina format)
        gsub(/ [12]:/, " ", $0)
        print
        next
    } {print}'
}

run_mapping() {
    local sample=$1 capseq_file=$2 reads_combined=$3
    local OUTDIR="$OUTPUT_DIR/$sample/$SUBFOLDER"
    local MAPPING_DIR="$OUTDIR/mapping_files"
    mkdir -p "$OUTDIR"
    local BASE="$sample"
    local BAM="$OUTDIR/${BASE}_bwa.bam"
    local SAM="$OUTDIR/${BASE}_temp.sam"
    local VCF="$OUTDIR/${BASE}_bwa.vcf.gz"
    local CONS="$OUTDIR/${BASE}_bwa_consensus.fasta"
    local LOG="$OUTDIR/${BASE}_bwa.log"
    local CAPSEQ="$OUTDIR/${BASE}_capseq.fasta"

    echo "Sample: $sample" > "$LOG"
    echo "Started: $(date)" >> "$LOG"

    local REGION_START=$(date +%s)
    local STEP_START

    STEP_START=$(date +%s)
    echo -n "     [1/4] Preparing reference... "
    sed 's/ .*//' "$capseq_file" > "$CAPSEQ"
    [ ! -s "$CAPSEQ" ] && { echo; echo "     ERROR: Empty reference"; return 1; }
    local N_LOCI=$(grep -c "^>" "$CAPSEQ")
    echo "($(step_time $STEP_START)) [$N_LOCI loci]"

    STEP_START=$(date +%s)
    echo -n "     [2/4] BWA index + mem... "
    bwa index "$CAPSEQ" 2>> "$LOG" || return 1
    bwa mem -t $THREADS "$CAPSEQ" "$reads_combined" > "$SAM" 2>> "$LOG"
    echo "($(step_time $STEP_START))"

    STEP_START=$(date +%s)
    echo -n "     [3/4] SAM→BAM processing... "
    samtools view -b "$SAM" 2>> "$LOG" | samtools sort -@ "$THREADS" -o "$BAM" 2>> "$LOG"
    rm -f "$SAM"
    samtools index "$BAM" 2>> "$LOG"
    samtools flagstat "$BAM" > "${BAM%.bam}_flagstat.txt" 2>> "$LOG"
    local MAPPED=$(grep "mapped (" "${BAM%.bam}_flagstat.txt" 2>/dev/null | head -1 | sed 's/.*(\(.*\)%.*/\1/')
    # FIXED: Added .gz extension
    samtools fastq -F 4 "$BAM" 2>> "$LOG" | gzip > "$OUTDIR/${BASE}_mapped.fastq.gz"
    echo "($(step_time $STEP_START))"

    STEP_START=$(date +%s)
    echo -n "     [4/4] Variant calling... "
    bcftools mpileup -I -Ov -f "$CAPSEQ" "$BAM" 2>> "$LOG" | bcftools call -mv -A -Oz -o "$VCF" 2>> "$LOG"
    bcftools index -f "$VCF" 2>> "$LOG"
    local NVARS=$(bcftools view -H "$VCF" 2>/dev/null | wc -l)
    
    if [ "$NVARS" -gt 0 ]; then
        bcftools consensus -i "(DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3]) >= $ALLELE_FREQ && (DP4[0]+DP4[1]+DP4[2]+DP4[3]) >= $READ_DEPTH && (DP4[2]+DP4[3]) >= $ALLELE_COUNT" -f "$CAPSEQ" "$VCF" 2>> "$LOG" | awk '{if(NR==1){print $0} else {if($0~/^>/){print "\n"$0} else {printf $0}}}' > "$CONS"
        echo "" >> "$CONS"
    else
        cp "$CAPSEQ" "$CONS"
    fi
    echo "($(step_time $STEP_START)) [$NVARS variants]"

    if [ $SKIP_LOCUS_FILES -eq 0 ]; then
        STEP_START=$(date +%s)
        echo -n "     [+]    Per-locus files... "
        mkdir -p "$MAPPING_DIR"
        if [ -n "$CLADE_ASSOC_DIR" ]; then
            local SAMPLE_CLADE_DIR="$CLADE_ASSOC_DIR/$sample"
            mkdir -p "$SAMPLE_CLADE_DIR"
        fi
        
        while read -r locus; do
            if [ $DELETE_BAM -eq 0 ]; then
                samtools view -b "$BAM" "$locus" 2>> "$LOG" > "$MAPPING_DIR/${locus}.bam"
            fi
            
            if [ -n "$CLADE_ASSOC_DIR" ]; then
                local LOCUS_BAM="$MAPPING_DIR/${locus}.bam"
                if [ -s "$LOCUS_BAM" ]; then
                    local READ_COUNT=$(samtools view -c "$LOCUS_BAM" 2>/dev/null || echo 0)
                    if [ "$READ_COUNT" -gt 0 ]; then
                        # FIXED: Output to .fastq.gz
                        samtools fastq -F 4 -F 256 "$LOCUS_BAM" 2>> "$LOG" | gzip > "$SAMPLE_CLADE_DIR/${locus}.fastq.gz"
                    fi
                fi
            fi
            
            local LREF_TMP="$MAPPING_DIR/${locus}_capseq_tmp.fasta"
            python3 - "$CAPSEQ" "$locus" "$LREF_TMP" << 'PY'
import sys
ref, target, outfile = sys.argv[1], sys.argv[2], sys.argv[3]
write = False
with open(ref) as f, open(outfile, "w") as o:
    for line in f:
        if line.startswith(">"): write = (line[1:].strip() == target)
        if write: o.write(line)
PY
            if [ "$NVARS" -gt 0 ]; then
                bcftools view -r "$locus" -Oz -o "$MAPPING_DIR/${locus}_tmp.vcf.gz" "$VCF" 2>> "$LOG"
                bcftools index -f "$MAPPING_DIR/${locus}_tmp.vcf.gz" 2>> "$LOG"
                bcftools consensus -i "(DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3]) >= $ALLELE_FREQ && (DP4[0]+DP4[1]+DP4[2]+DP4[3]) >= $READ_DEPTH && (DP4[2]+DP4[3]) >= $ALLELE_COUNT" -f "$LREF_TMP" "$MAPPING_DIR/${locus}_tmp.vcf.gz" 2>> "$LOG" | awk '{if(NR==1){print $0} else {if($0~/^>/){print "\n"$0} else {printf $0}}}' > "$MAPPING_DIR/${locus}_consensus.fasta"
                echo "" >> "$MAPPING_DIR/${locus}_consensus.fasta"
                rm -f "$MAPPING_DIR/${locus}_tmp.vcf.gz" "$MAPPING_DIR/${locus}_tmp.vcf.gz.csi"
            else
                cp "$LREF_TMP" "$MAPPING_DIR/${locus}_consensus.fasta"
            fi
            rm -f "$LREF_TMP"
            [ $DELETE_BAM -eq 1 ] && rm -f "$MAPPING_DIR/${locus}.bam"
        done < <(grep "^>" "$CAPSEQ" | sed 's/^>//')
        echo "($(step_time $STEP_START))"
    fi

    rm -f "$BAM" "${BAM}.bai" "${BAM%.bam}_flagstat.txt"
    local NSEQS=$(grep -c "^>" "$CONS" 2>/dev/null || echo "0")
    echo "     ✓ ${MAPPED:-0}% mapped | $NSEQS seqs | $NVARS variants | time: $(step_time $REGION_START)"
    return 0
}

START=$(date +%s)
SUCCESS=0
FAILED=0

for sample in "${SAMPLES[@]}"; do
    echo "========================================"
    echo "[$((SUCCESS+FAILED+1))/${#SAMPLES[@]}] $sample"
    echo "========================================"
    
    mapfile -t READ_FILES < <(find_read_files "$sample")
    if [ ${#READ_FILES[@]} -eq 0 ]; then
        echo "✗ No read files found"
        FAILED=$((FAILED+1)); continue
    fi
    
    SAMPLE_OUTDIR="$OUTPUT_DIR/$sample/$SUBFOLDER"
    mkdir -p "$SAMPLE_OUTDIR"
    
    echo -n "  [reference] Building... "
    RAW_SAMPLE_REF="$SAMPLE_OUTDIR/${sample}_raw_markers_ref.fasta"
    if ! build_sample_reference "$sample" "$RAW_SAMPLE_REF"; then
        echo "failed"; rm -f "$RAW_SAMPLE_REF"; FAILED=$((FAILED+1)); continue
    fi
    echo "✓ ($(grep -c '^>' "$RAW_SAMPLE_REF") loci)"
    
    STEP_START=$(date +%s)
    echo -n "  [reads] Combining (pair info stripped)... "
    COMBINED_READS="$SAMPLE_OUTDIR/${sample}_combined.fastq"
    
    # Combine all read files and strip pair information
    if [ ${#READ_FILES[@]} -eq 1 ]; then
        # Single file: just strip pair info
        strip_pair_info < "${READ_FILES[0]}" > "$COMBINED_READS"
    else
        # Multiple files: combine and strip pair info
        cat "${READ_FILES[@]}" | strip_pair_info > "$COMBINED_READS"
    fi
    
    READ_COUNT=$(wc -l < "$COMBINED_READS" | awk '{print $1/4}')
    
    if [ ! -s "$COMBINED_READS" ]; then
        echo "failed"; rm -f "$COMBINED_READS" "$RAW_SAMPLE_REF"; FAILED=$((FAILED+1)); continue
    fi
    echo "($(step_time $STEP_START)) [$READ_COUNT reads]"
    
    SAMPLE_OK=1
    run_mapping "$sample" "$RAW_SAMPLE_REF" "$COMBINED_READS" || SAMPLE_OK=0
    rm -f "$COMBINED_READS" "$RAW_SAMPLE_REF"
    
    if [ $SAMPLE_OK -eq 1 ]; then SUCCESS=$((SUCCESS+1)); else FAILED=$((FAILED+1)); fi
done

echo "========================================"
echo "Complete: $SUCCESS ok, $FAILED failed"
echo "Time: $(step_time $START)"
echo "Output: $OUTPUT_DIR/"
[ -n "$CLADE_ASSOC_DIR" ] && echo "Clade association: $CLADE_ASSOC_DIR/"
echo "========================================"