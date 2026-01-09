import numpy as np
import matplotlib.pyplot as plt

# File path
file = "orientation2_v2.bin"

# Read binary file
with open(file, "rb") as f:
    NX = np.fromfile(f, dtype=np.int32, count=1)[0]
    NY = np.fromfile(f, dtype=np.int32, count=1)[0]
    data = np.fromfile(f, dtype=np.float32)

print(f"nx:{NX} ny:{NY}")
total_cells = NX * NY
n1 = data[0 * total_cells : 1 * total_cells].reshape((NY, NX))
n2 = data[1 * total_cells : 2 * total_cells].reshape((NY, NX))
n3 = data[2 * total_cells : 3 * total_cells].reshape((NY, NX))
n4 = data[3 * total_cells : 4 * total_cells].reshape((NY, NX))

# Construct grain map: each pixel -> grain index
grain_map = np.zeros((NY, NX), dtype=int)
grain_map[n1 == 1] = 1
grain_map[n2 == 1] = 2
grain_map[n3 == 1] = 3
grain_map[n4 == 1] = 4

# Plot
plt.figure(figsize=(8, 6))
plt.imshow(grain_map, origin="lower", cmap="tab10", extent=[0, NX, 0, NY])
plt.colorbar(label="Grain ID (1–4)")
plt.title("Grain Structure from Boundaries.bin")
plt.xlabel("X")
plt.ylabel("Y")
plt.show()

#################################################################################

import numpy as np

# File path
orientation_file = "orientation2_v2.bin"

# Read binary file
with open(orientation_file, "rb") as f:
    NX = np.fromfile(f, dtype=np.int32, count=1)[0]
    NY = np.fromfile(f, dtype=np.int32, count=1)[0]
    data = np.fromfile(f, dtype=np.float32)

print(data.size)
print(NX)
print(NY)
total_cells = NX * NY
n1 = data[0 * total_cells : 1 * total_cells].reshape((NY, NX))
n2 = data[1 * total_cells : 2 * total_cells].reshape((NY, NX))
n3 = data[2 * total_cells : 3 * total_cells].reshape((NY, NX))
n4 = data[3 * total_cells : 4 * total_cells].reshape((NY, NX))

n1s=n2s=n3s=n4s=0
for i in range(0,NY):
    for j in range(0,NX):
        if(n1[i][j]==1):
            n1s+=1
        if(n2[i][j]==1):
            n2s+=1
        if(n3[i][j]==1):
            n3s+=1
        if(n4[i][j]==1):
            n4s+=1

# Check where all are zero
all_zero_mask = (n1 == 0) & (n2 == 0) & (n3 == 0) & (n4 == 0)

if np.any(all_zero_mask):
    positions = np.argwhere(all_zero_mask)
    print(f"There are {positions.shape[0]} positions where all orientations are zero.")
    print("Example positions (y,x):", positions[:10])  # first 10 positions
else:
    print("No position found where all orientations are zero.")

print(data[300*NX+519])
print(data[1*NX*NY+300*NX+519])
print(data[2*NX*NY+300*NX+519])
print(data[3*NX*NY+300*NX+519])
print(n1s)
print(n2s)
print(n3s)
print(n4s)



