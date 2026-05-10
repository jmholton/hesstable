#!/bin/bash
# Refine the 48-conformer ground-truth model (gt48.pdb) against real observed
# structure factors (refme_real.mtz).  Starting Rwork/Rfree is approximately
# 8.23% / 10.91%.
#
# With the current Refmac5 source (occ^2 Hessian), R diverges to ~38.7% / 40.6%
# by cycle 15 and rmsBond reaches ~0.24 A.  With the proposed modification
# (occ^1 Hessian), R converges to ~8.56% / 11.02% with rmsBond ~0.012 A.

set -e

refmac5 \
    XYZIN  gt48.pdb \
    XYZOUT vs_real_refined.pdb \
    HKLIN  refme_real.mtz \
    HKLOUT vs_real_refined.mtz \
<<EOF
LABIN FP=FP SIGFP=SIGFP FPART1=Fpart PHIP1=PHIpart FREE=FreeR_flag
NCYC 50
weight matrix 2
solvent no
scpart 1
make hout Y
make hydr Y
END
EOF
