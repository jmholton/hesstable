#!/bin/bash
# Refine the 48-conformer ground-truth model (gt48.pdb) against synthetic
# structure factors derived from itself (refme.mtz).
#
# With the current Refmac5 source (occ^2 Hessian), the perfect starting model
# (R ~ 0.79%) deteriorates to R ~ 47% within ~26 cycles.  With the proposed
# modification (occ^1 Hessian), R remains < 2% indefinitely.

set -e

refmac5 \
    XYZIN  gt48.pdb \
    XYZOUT gt48_refined.pdb \
    HKLIN  refme.mtz \
    HKLOUT gt48_refined.mtz \
<<EOF
LABIN FP=FP FPART1=Fpart PHIP1=PHIpart FREE=FreeR_flag
NCYC 50
weight matrix 2
solvent no
scpart 1
make hout Y
make hydr Y
END
EOF
