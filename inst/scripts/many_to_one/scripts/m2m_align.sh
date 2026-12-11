#!/bin/bash
# Usage: m2m_align.sh <pair id> <target genome> <query genome>
# Many-to-many alignment and its reductions, as nf-core/pairgenomealign 3.0.4 does with --m2m
# (subworkflows/local/pairalign_m2m): m2m = lastal; m2o = last-split -m1e-5;
# o2m = last-split --reverse -m1e-5; o2o = last-split --reverse -m1e-5 of m2o.
set -u -o pipefail
id="$1"; T="$2"; Q="$3"
O="$CS_WORKDIR/.cache/m2o"; G="$CS_WORKDIR/.cache/oik/genomes"
db="$O/db/$T.ry4"; t0=$(date +%s); step() { echo "$id: $1 done at $(( $(date +%s) - t0 )) s"; }
[ -s "$O/aln/$id.m2m.maf" ] || { lastal -P2 -C2 -D1e9 -p "$O/aln/$id.train" "$db" "$G/$Q.fa" > "$O/aln/$id.m2m.maf.tmp" && mv "$O/aln/$id.m2m.maf.tmp" "$O/aln/$id.m2m.maf" && step lastal; }
[ -s "$O/aln/$id.m2of.maf" ] || { last-split -m1e-5 "$O/aln/$id.m2m.maf" > "$O/aln/$id.m2of.maf.tmp" && mv "$O/aln/$id.m2of.maf.tmp" "$O/aln/$id.m2of.maf" && step split_m2o; }
[ -s "$O/aln/$id.o2m.maf" ] || { last-split --reverse -m1e-5 "$O/aln/$id.m2m.maf" > "$O/aln/$id.o2m.maf.tmp" && mv "$O/aln/$id.o2m.maf.tmp" "$O/aln/$id.o2m.maf" && step split_o2m; }
[ -s "$O/aln/$id.o2of.maf" ] || { last-split --reverse -m1e-5 "$O/aln/$id.m2of.maf" > "$O/aln/$id.o2of.maf.tmp" && mv "$O/aln/$id.o2of.maf.tmp" "$O/aln/$id.o2of.maf" && step split_o2o; }
for r in m2m m2of o2m o2of; do [ -s "$O/aln/$id.$r.tab" ] || maf-convert tab "$O/aln/$id.$r.maf" > "$O/aln/$id.$r.tab"; done; step tables
for r in m2m m2of o2m o2of; do echo "$id $r: $(grep -vc '^#' "$O/aln/$id.$r.tab") alignments"; done
ls -la "$O/aln/$id".m2m.maf | awk '{print $5, $9}'
