# /// script
# dependencies = []
# ///
"""Copy a pvc parameters file, overriding chosen samples' inbreeding coefficients in [inbreeding].

usage: uv run set_inbreeding.py IN.toml OUT.toml SAMPLE=VALUE [SAMPLE=VALUE ...]
       SAMPLE may be '*' to set every sample. Only the value changes; warrant and counts stay.
"""
import re
import sys


def main(inp, out, pairs):
    want = dict(p.split("=", 1) for p in pairs)
    lines = open(inp).read().split("\n")
    in_section, seen = False, set()
    for i, l in enumerate(lines):
        if l.startswith("["):
            in_section = l.strip() == "[inbreeding]"
            continue
        if not in_section:
            continue
        m = re.match(r'(\s*\{ sample = "([^"]+)", inbreeding_coefficient = \{ value = )([0-9.eE+-]+)(.*)', l)
        if not m:
            continue
        s = m.group(2)
        v = want.get(s, want.get("*"))
        if v is not None:
            lines[i] = f"{m.group(1)}{float(v)!r}{m.group(4)}"
            seen.add(s)
    missing = [s for s in want if s != "*" and s not in seen]
    if missing:
        sys.exit(f"samples not in [inbreeding]: {missing}")
    open(out, "w").write("\n".join(lines))
    print(f"{len(seen)} samples set", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
