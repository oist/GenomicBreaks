#!/bin/bash
# Many-to-one and one-to-one alignments of one pair of genomes, with the commands of nf-core/pairgenomealign 3.0.4
# (conf/modules.config, nextflow.config: seed RY4, tantan masking, both strands, -C2 -D1e9, mismap 1e-5), run with LAST 1542.
# Usage: m2o_align.sh <pair id> <target genome> <query genome>
set -u -o pipefail
id="$1"; T="$2"; Q="$3"
O="$CS_WORKDIR/.cache/m2o"; G="$CS_WORKDIR/.cache/oik/genomes"; mkdir -p "$O/db" "$O/aln"
db="$O/db/$T.ry4"; t0=$(date +%s); step() { echo "$id: $1 done at $(( $(date +%s) - t0 )) s"; }
[ -f "$db.prj" ] || { lastdb -P2 -R01 -c -U400 -uRY4 -S2 "$db" "$G/$T.fa" && step lastdb; }
[ -s "$O/aln/$id.train" ] || { last-train -P2 --revsym --gapsym --matsym -C2 -D1e9 "$db" "$G/$Q.fa" > "$O/aln/$id.train" && step last-train; }
[ -s "$O/aln/$id.m2o.maf" ] || { lastal -P2 --split-f=MAF+ -C2 -D1e9 -p "$O/aln/$id.train" "$db" "$G/$Q.fa" > "$O/aln/$id.m2o.maf.tmp" && mv "$O/aln/$id.m2o.maf.tmp" "$O/aln/$id.m2o.maf" && step lastal; }
[ -s "$O/aln/$id.o2o.maf" ] || { last-split --reverse -m1e-5 "$O/aln/$id.m2o.maf" > "$O/aln/$id.o2o.maf.tmp" && mv "$O/aln/$id.o2o.maf.tmp" "$O/aln/$id.o2o.maf" && step last-split; }
for r in m2o o2o; do [ -s "$O/aln/$id.$r.tab" ] || maf-convert tab "$O/aln/$id.$r.maf" > "$O/aln/$id.$r.tab"; done; step tables
echo "$id: m2o $(grep -c '^a ' "$O/aln/$id.m2o.maf") alignments, o2o $(grep -c '^a ' "$O/aln/$id.o2o.maf"); $(du -sh "$O/aln/$id.m2o.maf" | cut -f1) and $(du -sh "$O/aln/$id.o2o.maf" | cut -f1)"
grep -c "" "$O/aln/$id.train" >/dev/null && grep "^#last\|substitution percent identity" "$O/aln/$id.train" | tail -3
