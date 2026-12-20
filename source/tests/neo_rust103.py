"""Compare Rust and NumPy FP64 packed RHF transforms, independent of SCF."""
import json
import os
import statistics
import time
from unittest.mock import patch

import numpy as np
from aether_research.multicomponent import _pack_rhf


def main():
    rng = np.random.default_rng(42)
    data = []
    for n,first in [(10,0),(24,17),(53,0),(53,51),(90,0),(90,85)]:
        p = n*(n+1)//2
        raw = rng.normal(size=p*(p+1)//2)
        times = [[],[]]
        for k in range(3):
            work = []
            for i in [k%2,1-k%2]:
                with patch.dict(os.environ, {"AETHER_RUST":str(i)}):
                    a = raw.copy()
                    start = time.perf_counter()
                    op = _pack_rhf(a,n,first_ao=first)
                    times[i].append(time.perf_counter()-start)
                    if op.packing_backend != ["numpy","rust"][i]:
                        raise RuntimeError("Set AETHER_RUST_LIBRARY to the current native build")
                    work.append(a)
            if not np.array_equal(work[0],work[1]):
                raise ValueError("Packed operator mismatch")
        data.append(dict(n=n,first=first,raw=times,numpy=statistics.median(times[0]),rust=statistics.median(times[1])))
    print(json.dumps(data,indent=2))


if __name__=="__main__":
    main()
