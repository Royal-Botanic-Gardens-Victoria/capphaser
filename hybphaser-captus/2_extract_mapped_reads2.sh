#!/bin/bash
############
set +e
set -u
set -o pipefail

BASEDIR="./"
OUTDIR="./mapped_reads/"
DEDUPSEQ="FALSE"
NAMELIST="not-a-file"

while getopts 'b:o:sn:' OPTION; do
  case "$OPTION" in
    b)
      BASEDIR=$OPTARG
      ;;         
    o)
      OUTDIR=$OPTARG
      ;;         
    s)
      DEDUPSEQ="TRUE"
      ;;         
    n)
      NAMELIST=$OPTARG
      ;;         
    ?)
      echo "Usage: $(basename $0) [-n namelist.txt] [-b base_folder] [-o output_folder] [-s]"
      echo ""
      echo "Options:"
      echo "  -b <PATH> Base folder containing sample subdirectories with .fastq.gz files"
      echo "  -o <PATH> Output folder (default: ./mapped_reads/)"
      echo "  -n <PATH> Namelist file (optional)"
      echo "  -s Select if duplicated sequences should be removed"
      exit 1
      ;;
  esac
done
shift "$(($OPTIND -1))"

mkdir -p $OUTDIR

# Use namelist if provided, otherwise find all subdirectories
if [[ -f $NAMELIST ]]; then
    SAMPLES=$(cat "$NAMELIST" | tr -d '\r' | grep -v '^$')
else
    SAMPLES=$(find "$BASEDIR" -maxdepth 1 -type d | grep -v "^$BASEDIR$" | sort | xargs -n1 basename)
fi

for SAMPLE in $SAMPLES; do
    echo "Generating on-target reads files for $SAMPLE"
    
    SAMPLE_DIR="$BASEDIR/$SAMPLE"
    
    if [[ ! -d "$SAMPLE_DIR" ]]; then
        echo "  Warning: Directory $SAMPLE_DIR not found, skipping"
        continue
    fi
    
    OUTPUT_FILE="$OUTDIR/${SAMPLE}_mapped_reads.fasta"
    
    # Find all .fastq.gz files for this sample and convert to FASTA
    # MODIFIED: Look for .fastq.gz files directly in sample directory
    find "$SAMPLE_DIR" -name "*.fastq.gz" | while read -r fastq_file; do
        # Convert FASTQ to FASTA (4 lines per read: header, seq, +, qual)
        # Take line 1 (header, replace @ with >) and line 2 (sequence)
        zcat "$fastq_file" | awk 'NR%4==1 {print ">" substr($0,2)} NR%4==2 {print}'
    done > "$OUTPUT_FILE"
    
    # Check if file has content
    if [[ ! -s "$OUTPUT_FILE" ]]; then
        echo "  Warning: No reads found for $SAMPLE"
        rm -f "$OUTPUT_FILE"
        continue
    fi
    
    echo "  Collected $(grep -c "^>" "$OUTPUT_FILE") reads"

    # Optional deduplication
    if [[ $DEDUPSEQ == "TRUE" ]]; then 
        echo "  Deduplicating reads for $SAMPLE"
        
        # Deduplicate based on sequence content
        sed -e '/^>/s/$/@/' -e 's/^>/#/' "$OUTPUT_FILE" | \
            tr -d '\n' | tr "#" "\n" | tr "@" "\t" | \
            sort -u -t $'\t' -f -k 2,2 | \
            sed -e 's/^/>/' -e 's/\t/\n/' | \
            tail -n +2 > "$OUTDIR/${SAMPLE}_mapped_reads_dedup-seq.fasta"
        
        rm "$OUTPUT_FILE"
        echo "  Saved deduplicated reads to ${SAMPLE}_mapped_reads_dedup-seq.fasta"
    else
        echo "  Saved all reads to ${SAMPLE}_mapped_reads.fasta"
    fi

done

echo ""
echo "Done! Output in: $OUTDIR"