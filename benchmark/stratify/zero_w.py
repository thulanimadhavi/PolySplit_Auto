import sys
import numpy as np
w = np.load(sys.argv[1], mmap_mode='r')
np.save(sys.argv[2], np.zeros(w.shape, dtype=w.dtype))
