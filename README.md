# 1D One-Group Neutron Diffusion (Slab)

Basic finite-difference power-iteration solver for the steady-state 1D one-group neutron diffusion equation in a homogeneous slab.

Compares the numerical fundamental eigenvalue (`k_eff`) and normalized flux distribution against the analytical cosine/sine solution.

![Neutron Flux Profile](flux_profile.png)

## Run
```bash
pip install -r requirements.txt
python diffusion_1d.py
```
