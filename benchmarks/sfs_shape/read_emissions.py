"""Read the inbreeding-segment model's first-pass emission file (`PVCAZEM2`, written by
`src/calling/local_inbreeding/emission_file.rs` on branch `windowed-f-en2`) into numpy arrays,
drop the sites the hidden-duplication filter tagged in the same run's calls, and save an .npz.

    uv run --no-project --with numpy --with zstandard python read_emissions.py \
        <emissions.bin> <calls.vcf.gz> <out.npz>

The .npz holds `contig` (index in the reference), `position` (1-based), `gl` (sites × samples × 3,
natural-log likelihoods of 0/1/2 alternative copies relative to the sample's best, from the Phred
bytes; a sample whose reads say nothing has three zeros), `samples` (names, in the VCF header's
order, which is the run's order), and `dup` (the site was tagged hiddenDup; already removed).
"""

import gzip
import struct
import sys

import numpy as np
import zstandard


def read(path):
    dctx = zstandard.ZstdDecompressor()
    with open(path, "rb") as fh:
        data = fh.read()
    assert data[:8] == b"PVCAZEM2", data[:8]
    (n_samples,) = struct.unpack_from("<I", data, 8)
    off = 12
    heads, gls = [], []
    while off < len(data):
        (n_sites,) = struct.unpack_from("<I", data, off)
        (tab_len,) = struct.unpack_from("<Q", data, off + 4)
        off += 12
        tab = dctx.decompress(data[off:off + tab_len], max_output_size=n_sites * 24)
        off += tab_len
        heads.append(np.frombuffer(tab, dtype=np.dtype([("contig", "<u4"), ("position", "<u8"),
                                                          ("freq", "<f4"), ("scored", "<f4")])))
        lens = struct.unpack_from(f"<{n_samples}I", data, off)
        off += 4 * n_samples
        chunk = np.empty((n_sites, n_samples, 3), dtype=np.uint8)
        for j, ln in enumerate(lens):
            raw = dctx.decompress(data[off:off + ln], max_output_size=n_sites * 3)
            chunk[:, j, :] = np.frombuffer(raw, dtype=np.uint8).reshape(n_sites, 3)
            off += ln
        gls.append(chunk)
    return np.concatenate(heads), np.concatenate(gls), n_samples


def vcf_info(path):
    samples, dup = None, set()
    contigs = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("##contig"):
                contigs.append(line.split("ID=")[1].split(",")[0].rstrip(">\n"))
            elif line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
            elif not line.startswith("#"):
                f = line.split("\t", 8)
                if "hiddenDup" in f[6]:
                    # tag every base of the record
                    for p in range(int(f[1]), int(f[1]) + len(f[3])):
                        dup.add((f[0], p))
    return samples, dup, contigs


def main(em, vcf, out):
    head, phred, n = read(em)
    samples, dup, contigs = vcf_info(vcf)
    assert len(samples) == n, (len(samples), n)
    names = np.array([contigs[c] for c in head["contig"]])
    is_dup = np.array([(c, int(p)) in dup for c, p in zip(names, head["position"])])
    keep = ~is_dup
    gl = -(phred[keep].astype(np.float32)) * (np.log(10) / 10)
    np.savez_compressed(out, contig=names[keep], position=head["position"][keep],
                        freq=head["freq"][keep], gl=gl, samples=np.array(samples))
    print(f"{em}: {len(head)} sites, {is_dup.sum()} tagged hiddenDup and removed, {n} samples")


if __name__ == "__main__":
    main(*sys.argv[1:4])
