"""Read the per-sample genotype likelihoods that pvc's inbreeding-segment first pass writes
(branch windowed-f / windowed-f-en2, `PVC_AUTOZYGOSITY=estimate PVC_AUTOZYGOSITY_KEEP_EMISSIONS=1`,
file `<parameters>.autozygosity_emissions.bin`; format in
src/calling/local_inbreeding/emission_file.rs).

Sites: every cohort locus where calling's candidate selection keeps exactly two one-base alleles,
reference and one alternative, with at least half an expected alternative copy in the cohort.
Per sample per site: three Phred bytes (0, 1, 2 alternative copies) relative to its best genotype;
(0, 0, 0) where the sample has no reads.

    load(path) -> dict(contig, position, frequency, scored, L (sites, samples, 3), observed (sites, samples))
"""

import struct
import sys

import numpy as np
import zstandard


def load(path):
    dz = zstandard.ZstdDecompressor()
    contigs, positions, freqs, scored, slices_all = [], [], [], [], []
    with open(path, "rb") as fh:
        if fh.read(8) != b"PVCAZEM2":
            raise ValueError(f"{path}: not a PVCAZEM2 file")
        (N,) = struct.unpack("<I", fh.read(4))
        while True:
            head = fh.read(4)
            if not head:
                break
            (n,) = struct.unpack("<I", head)
            (slen,) = struct.unpack("<Q", fh.read(8))
            raw = dz.decompress(fh.read(slen), max_output_size=n * 20)
            rec = np.frombuffer(raw, dtype=np.dtype([("c", "<u4"), ("p", "<u8"), ("f", "<f4"), ("s", "<f4")]))
            contigs.append(rec["c"]); positions.append(rec["p"]); freqs.append(rec["f"]); scored.append(rec["s"])
            lens = struct.unpack(f"<{N}I", fh.read(4 * N))
            block = np.empty((n, N, 3), dtype=np.uint8)
            for i, ln in enumerate(lens):
                block[:, i, :] = np.frombuffer(dz.decompress(fh.read(ln), max_output_size=n * 3), dtype=np.uint8).reshape(n, 3)
            slices_all.append(block)
    phred = np.concatenate(slices_all)
    observed = phred.any(axis=-1)
    L = np.power(10.0, -phred.astype(np.float64) / 10.0)
    return dict(contig=np.concatenate(contigs), position=np.concatenate(positions),
                frequency=np.concatenate(freqs), scored=np.concatenate(scored), L=L, observed=observed)


if __name__ == "__main__":
    d = load(sys.argv[1])
    L, obs = d["L"], d["observed"]
    print("sites", L.shape[0], "samples", L.shape[1])
    print("contigs", np.unique(d["contig"], return_counts=True))
    print("samples with data a site: median", np.median(obs.sum(1)))
    print("sites with data a sample: min/median/max", obs.sum(0).min(), np.median(obs.sum(0)), obs.sum(0).max())
    f = d["frequency"]
    print("frequency deciles", np.round(np.quantile(f, np.linspace(0, 1, 11)), 3))
