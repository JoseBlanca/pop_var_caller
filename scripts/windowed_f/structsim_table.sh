#!/bin/bash
# The structured cohort's scores per sample class, arms main / principled / segments / segments
# with group frequencies. Run from the directory the score tables were copied into (the home
# directory's layout on rick): pop_var_caller-principled-ma/tmp/structsim/... and
# pop_var_caller-windowed-priors/tmp/structsim_segments/...
# Each cell: true hets found (of true hets) | false hets (hom-alt called het + ref called het).
P=pop_var_caller-principled-ma/tmp/structsim
S=pop_var_caller-windowed-priors/tmp/structsim_segments
sum() { # file -> class true_het found false
  [ -s "$1" ] || { echo "-"; return; }
  awk -F'\t' 'NR>1 { k=substr($1,1,3); if ($4=="true_het") t[k]+=$5; if ($4=="true_het_found") f[k]+=$5;
    if ($4=="homalt_called_het" || $4=="ref_called_het") x[k]+=$5; ks[k]=1 }
    END { for (k in ks) printf "%s %d %d %d\n", k, t[k], f[k], x[k] }' "$1"
}
for c in all ten; do for fst in 0 0.05 0.25; do for d in 3x 10x 30x; do
  echo "### $c, F_ST $fst, $d"
  echo "| class | true hets | found: main / principled / segments / groups | false hets: main / principled / segments / groups |"
  echo "|---|---|---|---|"
  { sum $P/fst$fst/main/runs/$d/$c/calls_run.score.tsv | sed 's/^/main /'
    sum $P/fst$fst/principled/runs/$d/$c/calls_run.score.tsv | sed 's/^/base /'
    sum $S/fst$fst/$d/$c/az/calls.vcf.gz.score.tsv | sed 's/^/az /'
    sum $S/fst$fst/$d/$c/az_groups/calls.vcf.gz.score.tsv | sed 's/^/groups /'; } |
  awk '$2 != "-" { a[$2" "$1]=$4; x[$2" "$1]=$5; t[$2]=$3; ks[$2]=1 }
    END { n=split("main base az groups", arm, " ")
      for (k in ks) { f=""; e=""
        for (i=1;i<=n;i++) { v=((k" "arm[i]) in a) ? a[k" "arm[i]] : "-"; w=((k" "arm[i]) in x) ? x[k" "arm[i]] : "-"
          f=f (i>1?" / ":"") v; e=e (i>1?" / ":"") w }
        printf "| %s | %d | %s | %s |\n", k, t[k], f, e } }' | sort
done; done; done
