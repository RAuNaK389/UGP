import numpy as np
import matplotlib.pyplot as plt
import math
ny = 1024
nx = 1024
n_orient = 36
n_files = 11
time_step = 400

# data = np.empty((n_files, ny * nx), dtype=np.float32)  # concentration
data_h = np.empty((n_files, n_orient * ny * nx), dtype=np.float32)  # eta fields
values = np.empty((n_files, ny * nx), dtype=np.float32)  # product of eta_i

# Load data from files
for i in range(n_files):
    filename_h = f"h_new_{i * time_step}.bin"
    data_h[i] = np.fromfile(filename_h, dtype=np.float32)

# Compute product of eta_i at each grid point
for i in range(n_files):
    for j in range(ny * nx):
        sum = 0
        for k in range(n_orient):
            sum += data_h[i, k * ny * nx + j]*data_h[i, k * ny * nx + j]
        values[i, j] = sum

n_cols = math.ceil(math.sqrt(n_files))  # Round up square root
n_rows = math.ceil(n_files / n_cols)


fig, axes = plt.subplots(n_rows, n_cols, figsize=(5 * n_cols, 5 * n_rows))
axes = axes.flatten()

for i in range(n_files):
    orient = values[i].reshape((ny, nx))

    ax = axes[i]
    im = ax.imshow(orient, cmap='hot', origin='lower')
    ax.set_title(f"t = {i * time_step}")
    ax.axis('off')

# Delete unused axes if n_files < total subplots
for idx in range(n_files, len(axes)):
    fig.delaxes(axes[idx])

# Shared colorbar
cbar = fig.colorbar(im, ax=axes.tolist(), shrink=0.6, location='right')
cbar.set_label("Microstructure")

plt.suptitle("Grain Boundary Overlay", fontsize=16)
# plt.tight_layout(rect=[0, 0, 0.95, 0.96])  # Optional
plt.show()