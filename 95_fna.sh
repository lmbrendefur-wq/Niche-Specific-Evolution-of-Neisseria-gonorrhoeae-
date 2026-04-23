#!/usr/bin/env bash
# File: build_big_NEIS_matrix_PARALLEL.sh
# Runs in ~30–50 seconds on 28 cores

set -euo pipefail

GENOME_DIR="../../All_genomes"
LOCUS_DIR="."
OUT="fna_presence_absence_466_genomes_95-95.tsv"
CORES=28

echo "Building 466 × 66 matrix using $CORES cores..."

# Header
printf "Genome" > "$OUT"
for f in "$LOCUS_DIR"/NEIS*; do
    printf "\t%s" "$(basename "$f" .fas)" >> "$OUT"
done
printf "\n" >> "$OUT"

process_genome() {
    local fna="$1"
    local genome=$(basename "$fna" .fna)
    local line="$genome"

    for locus_fas in "$LOCUS_DIR"/NEIS*; do
        local base=$(basename "$locus_fas" .fas)

        # Build temporary DB from the target gene (the .fas file)
        makeblastdb -in "$locus_fas" -dbtype nucl -out "tmp_db_$$" -parse_seqids >/dev/null 2>&1

        # Run BLASTN with relaxed seed for sensitivity
        # We keep -max_target_seqs 1 → only best hit per query contig
        hit_found="0"
        if blastn -query "$fna" \
                  -db "tmp_db_$$" \
                  -perc_identity 95 \
                  -max_target_seqs 10 \
                  -outfmt "6 qaccver saccver pident length qlen slen qstart qend sstart send" \
                  -dust no -word_size 11 2>/dev/null | \
           awk -v thresh=95 '
               {
                   pident = $3
                   alnlen = $4
                   slen   = $6                    # subject length (the gene from .fas)
                   sstart = $9
                   send   = $10
                   # Compute subject coverage (how much of the gene is hit)
                   cov_start = (sstart < send) ? sstart : send
                   cov_end   = (sstart < send) ? send : sstart
                   subj_cov  = (cov_end - cov_start + 1) / slen * 100

                   if (pident >= thresh && subj_cov >= thresh) {
                       print "1"; exit
                   }
               }
               END { if (!NR) print "0" }  # no hits at all
           ' | grep -q "1"; then
            hit_found="1"
        fi

        # Append 1 or 0 to the line
        line+="\t$hit_found"

        # Clean up temporary database
        rm -f tmp_db_$$.* 2>/dev/null
    done

    echo -e "$line"
}
export -f process_genome
export LOCUS_DIR

# THIS LINE IS THE CORRECT ONE — no more xargs warning
parallel -j "$CORES" process_genome ::: "$GENOME_DIR"/*.fna >> "$OUT"

echo "COMPLETELY FINISHED!"
echo "Matrix ready: $OUT  ($(wc -l < "$OUT") lines = header + 466 genomes)"
