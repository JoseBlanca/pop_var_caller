"""Step 4 on tomato: main and the branch against GATK, and against each other.

    python3 tomato_agreement.py <run dir> <reference> <regions.bed> <gatk calls.vcf.gz>

The run dir holds `calls_main.vcf.gz` and `calls_groups.vcf.gz` (`run_cg_tomato.sh`). Counts use
the suite's agreement (benchmarks/suite/lib/agreement.py): one sample's genotype at one variant,
normalised with `bcftools norm -m -any -a`, split into SNPs and indels.
"""

import os
import subprocess
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "suite"))
from lib import agreement  # noqa: E402

run, reference, regions, gatk = sys.argv[1:5]
samples = subprocess.run(["bcftools", "query", "-l", gatk], capture_output=True, text=True,
                         check=True).stdout.split()
pairs = [("main", "GATK", f"{run}/calls_main.vcf.gz", gatk),
         ("groups", "GATK", f"{run}/calls_groups.vcf.gz", gatk),
         ("main", "groups", f"{run}/calls_main.vcf.gz", f"{run}/calls_groups.vcf.gz")]
print("a\tb\tvariant_type\t" + "\t".join(agreement.OUTCOMES))
for a, b, va, vb in pairs:
    counts = agreement.compare(va, vb, reference, regions, samples)
    for vtype, outcomes in counts.items():
        print(a, b, vtype, *[outcomes[o] for o in agreement.OUTCOMES], sep="\t")
