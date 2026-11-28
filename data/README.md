# Data (not committed)

Run `data/fetch.sh` to download into `data/raw/` (git-ignored). It is pinned to fixed commits of Cobaya's data repos
(fetched 2026-11-28):

- DESI DR2 BAO, 13 measurements with covariance ([arXiv:2503.14738](https://arxiv.org/abs/2503.14738)):
  CobayaSampler/bao_data@bb0c1c9, `desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_{mean,cov}.txt`
- DES-Dovekie, the recalibrated DES-SN5YR, 1820 SNe ([arXiv:2511.07517](https://arxiv.org/abs/2511.07517)):
  CobayaSampler/sn_data@61d9643, `DES-Dovekie/`
- Pantheon+, 1701 light curves, of which 1590 have z > 0.01 ([arXiv:2202.04077](https://arxiv.org/abs/2202.04077)):
  CobayaSampler/sn_data@61d9643, `PantheonPlus/`
- Later: Planck/ACT CMB likelihoods via Cobaya
