# Simulation pipeline for the interactive pages

Reproduces everything in `data/` (about 20 min of compute on 4 cores and 8 GB of RAM).

```bash
pip install numpy scipy numba camb
python pm.py 320 640 160 run320          # 2LPT ICs at z=24 + PM run, writes pos_z*.npy
python post.py run320 320 150000         # FoF halos, Tinker+08 mass calibration, slab + catalogues
python post2.py run320 SHMR.ecsv         # P_lin, xi_mm(r), HMF, SHMR table
python clustering.py run320              # xi(r) and bias of SHMR-populated centrals
cp run320/web/* ../../data/
```

`SHMR.ecsv` is from https://github.com/mShuntov/SMF_in_COSMOS-Web_Shuntov2024 (Shuntov et al. 2025).
