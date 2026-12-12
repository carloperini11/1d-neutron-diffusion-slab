# 1D One-Group Neutron Diffusion (Slab)

One-group neutron diffusion in a bare homogeneous slab, solved with finite differences and power iteration and benchmarked against the analytical fundamental mode. The numerical k_eff (1.07154) matches the analytical value (1.07155) within about 1 pcm. Zero-flux boundary conditions, 100 nodes, converged in 87 power iterations.

![Neutron Flux Profile](flux_profile.png)

## Run
```bash
pip install -r requirements.txt
python diffusion_1d.py
```
