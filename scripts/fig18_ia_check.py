"""Numerical check of closed-form interference alignment: 3-user MIMO IC, 2 antennas everywhere, 1 stream per user."""
import numpy as np
rng = np.random.default_rng(1)
H = {(i, j): rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)) for i in range(3) for j in range(3)}  # H[i,j]: Tx j -> Rx i
inv = np.linalg.inv
E = inv(H[0, 2] @ inv(H[1, 2]) @ H[1, 0]) @ (H[0, 1] @ inv(H[2, 1]) @ H[2, 0])
w, V = np.linalg.eig(E); v1 = V[:, 0]
v2 = inv(H[2, 1]) @ H[2, 0] @ v1; v3 = inv(H[1, 2]) @ H[1, 0] @ v1
v = [v1, v2, v3]
for i in range(3):
    des = H[i, i] @ v[i]; ints = [H[i, j] @ v[j] for j in range(3) if j != i]
    M = np.column_stack(ints); s = np.linalg.svd(M, compute_uv=False); M2 = np.column_stack([des, ints[0]])
    print(i+1, 'interference sing. values', s, 'det[desired, interf]', abs(np.linalg.det(M2)))
