"""Collect the cost of each run: calling with the genome-wide coefficient against the autozygosity
step (first pass, fit, calling), wall-clock and peak memory, emission file and segments.

    uv run --no-project python costs.py <label>=<run dir with base/ and az/> ...
"""
import re
import sys


def read_time(path):
    text = open(path).read()
    real = float(re.search(r"([\d.]+) real", text).group(1))
    user = float(re.search(r"([\d.]+) user", text).group(1))
    rss = int(re.search(r"(\d+)\s+maximum resident set size", text).group(1))
    step = re.search(r"first pass ([\d.]+) s, (\d+) sites, emission file (\d+) bytes; fit ([\d.]+) s"
                     r" in (\d+) batch\(es\); (\d+) segments, segments file \S+ \((\d+) bytes\)", text)
    return real, user, rss, step


print("| run | calling, genome-wide F: wall s / CPU s / peak MB | with the step: wall s / CPU s / peak MB | first pass s | fit s | sites | emission MB | segments | segments file MB |")
print("|---|---|---|---|---|---|---|---|---|")
for arg in sys.argv[1:]:
    label, d = arg.split("=", 1)
    base_real, base_user, base_rss, _ = read_time(f"{d}/base/time.txt")
    az_real, az_user, az_rss, step = read_time(f"{d}/az/time.txt")
    first, sites, emission, fit, batches, segments, seg_bytes = step.groups()
    print(f"| {label} | {base_real:.0f} / {base_user:.0f} / {base_rss / 1e6:.0f} | {az_real:.0f} / {az_user:.0f} / {az_rss / 1e6:.0f} | "
          f"{float(first):.0f} | {float(fit):.0f} | {int(sites):,} | {int(emission) / 1e6:.1f} | "
          f"{int(segments):,} | {int(seg_bytes) / 1e6:.2f} |")
