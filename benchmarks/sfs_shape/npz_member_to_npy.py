"""Copy one array out of a compressed .npz into a plain .npy, a block of rows at a time, so that it
can then be opened with np.load(..., mmap_mode="r") and read window by window. Memory use is one
block (default 50,000 rows), not the whole array.

    uv run --no-project --with numpy python npz_member_to_npy.py <in.npz> <member> <out.npy>
"""
import sys
import zipfile

import numpy as np
from numpy.lib import format as npf

ROWS = 50_000


def main(inp, member, out):
    with zipfile.ZipFile(inp) as z, z.open(member + ".npy") as fh:
        version = npf.read_magic(fh)
        read = {(1, 0): npf.read_array_header_1_0, (2, 0): npf.read_array_header_2_0}[version]
        shape, fortran, dtype = read(fh)
        assert not fortran
        row_bytes = int(np.prod(shape[1:])) * dtype.itemsize
        with open(out, "wb") as dst:
            npf.write_array_header_2_0(dst, {"descr": npf.dtype_to_descr(dtype), "fortran_order": False,
                                             "shape": shape})
            for start in range(0, shape[0], ROWS):
                n = min(ROWS, shape[0] - start)
                dst.write(fh.read(n * row_bytes))
        print(out, shape, dtype)


if __name__ == "__main__":
    main(*sys.argv[1:4])
