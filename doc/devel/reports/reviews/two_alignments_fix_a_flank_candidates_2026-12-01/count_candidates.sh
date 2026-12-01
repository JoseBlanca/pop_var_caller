#!/usr/bin/env bash
# count_candidates.sh <explain.tsv>...: alternative candidates per STR bundle locus (one sample, so
# per locus-sample) from `call-from-psps --explain-loci` tables: bundle loci, candidates kept,
# of them offered by the flank-and-repeat rule with no read showing them whole, and the share of
# loci with at least one such offer.
for f in "$@"; do
  grep -v '^#' "$f" | awk -F'\t' -v f="$f" '
    $4=="locus" { kind[$1":"$2":"$3]=$7 }
    $4=="allele" && $7 ~ /^kept_as_candidate_/ && $7 != "kept_as_candidate_0" {
      key=$1":"$2":"$3; kept[key]++; if ($8 ~ /offered=flank_and_repeat/) { off[key]++ } }
    END { for (k in kind) if (kind[k]=="repeat_bundle") { n++; c+=kept[k]; o+=off[k]; if (off[k]>0) lo++ }
          printf "%s\tbundle loci %d\talternatives kept %d (%.3f a locus)\tappended by the rule %d (%.3f a locus)\tloci with an appended one %d\n", f, n, c, c/n, o, o/n, lo }'
done
