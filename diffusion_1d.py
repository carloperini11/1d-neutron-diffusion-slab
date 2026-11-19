import numpy as np
import matplotlib.pyplot as plt

# 1-group homogenized core parameters
L = 120.0         # Slab width [cm]
D = 1.25          # Diffusion coefficient [cm]
Sa = 0.085        # Absorption cross section [1/cm]
nuSf = 0.092      # Nu-fission cross section [1/cm]

N = 100
x = np.linspace(0.0, L, N)
dx = x[1] - x[0]

# Finite-difference matrix for -D * d2(phi)/dx2 + Sa * phi = (1/k) * nuSf * phi
A = np.zeros((N, N))
for i in range(1, N - 1):
    A[i, i - 1] = -D / dx**2
    A[i, i] = 2.0 * D / dx**2 + Sa
    A[i, i + 1] = -D / dx**2

# Zero-flux boundary conditions
A[0, 0] = 1.0
A[-1, -1] = 1.0

# Power iteration
phi = np.ones(N)
phi[0] = phi[-1] = 0.0
k_eff = 1.0

for _ in range(2000):
    rhs = (nuSf / k_eff) * phi
    rhs[0] = rhs[-1] = 0.0
    phi_new = np.linalg.solve(A, rhs)

    k_new = k_eff * (np.sum(nuSf * phi_new) / np.sum(nuSf * phi))
    phi_new /= np.max(phi_new)

    if abs(k_new - k_eff) < 1e-6:
        k_eff = k_new
        phi = phi_new
        break
    k_eff = k_new
    phi = phi_new

# Analytical fundamental mode
k_exact = nuSf / (Sa + D * (np.pi / L)**2)
phi_exact = np.sin(np.pi * x / L)

print(f"k_eff (analytical): {k_exact:.5f}")
print(f"k_eff (numerical):  {k_eff:.5f}")

plt.figure(figsize=(7, 4.5))
plt.plot(x, phi_exact, 'k-', linewidth=1.8, label=f'Analytical sin(pi*x/L) (k = {k_exact:.4f})')
plt.plot(x, phi, 'ro', markersize=3.5, markevery=3, label=f'1D Finite Diff. (k = {k_eff:.4f})')
plt.xlabel('Position x [cm]')
plt.ylabel('Normalized Neutron Flux')
plt.title('1D One-Group Neutron Diffusion in a Homogeneous Slab')
plt.grid(True, alpha=0.3)
plt.legend()
plt.tight_layout()
plt.savefig('flux_profile.png', dpi=200)
