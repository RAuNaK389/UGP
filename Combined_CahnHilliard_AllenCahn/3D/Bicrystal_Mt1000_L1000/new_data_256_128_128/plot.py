import numpy as np
data = np.fromfile('c_new_50.bin', dtype=np.float32)
print("Mean:", data.mean(), "Max:", data.max(), "Min:", data.min())