#!/bin/sh
# Download the stage 4 data into data/raw/, pinned to the Cobaya data repos at fixed commits.
set -e
cd "$(dirname "$0")"
BAO=https://raw.githubusercontent.com/CobayaSampler/bao_data/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2
SN=https://raw.githubusercontent.com/CobayaSampler/sn_data/61d96434cafc2770928322c38e5a750e686368ae
for f in desi_gaussian_bao_ALL_GCcomb_mean.txt desi_gaussian_bao_ALL_GCcomb_cov.txt; do curl -sSfL --create-dirs -o raw/desi_dr2/$f $BAO/$f; done
for f in DES-Dovekie_HD.csv covtot_inv_000.npz; do curl -sSfL --create-dirs -o raw/des_dovekie/$f $SN/DES-Dovekie/$f; done
for f in Pantheon+SH0ES.dat Pantheon+SH0ES_STAT+SYS.cov; do curl -sSfL --create-dirs -o raw/pantheonplus/$f $SN/PantheonPlus/$f; done
