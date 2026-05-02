# hesstable — Refmac5 Hessian fix for multi-conformer structures

## Problem

When refining a structure with k alternate conformers each at occupancy occ = 1/k,
Refmac5's Newton-Raphson shifts are amplified by a factor of ~k for every atom.
For k = 48 conformers (occ ≈ 0.021) this means shifts are ~48× too large,
causing bond collapse, sp² plane buckling, and refinement divergence.

**Root cause**: The X-ray Hessian diagonal (curvature) scales as occ², while the
gradient scales as occ¹, so the shift = grad/curv ∝ 1/occ.  The occ² scaling is
an artefact of the finite-difference approximation used in the normal-matrix
accumulation; the physically correct curvature scales as occ¹.

A secondary effect: SCALXRAY = GEOMDIAG / XRAYDIAG.  With occ² Hessian, XRAYDIAG
∝ 1/k, inflating SCALXRAY by ~k and over-weighting X-ray data relative to
geometry restraints.

## Fix

Change the Hessian diagonal from occ² to occ¹ in two code paths:

### `fast_hessian_tabulation.f` (lines 722, 724)

Used when the fast tabulation approximation is active.

```fortran
! Before:
H_XX  = OCCUP_mod(ATOM_IND,im)**2 * PP_D_INT * VOLUME4
H_UU(1) = OCCUP_mod(ATOM_IND,im)**2 * BB_D_INT * VOLUME4 * pisq8**2.

! After:
H_XX  = OCCUP_mod(ATOM_IND,im) * PP_D_INT * VOLUME4
H_UU(1) = OCCUP_mod(ATOM_IND,im) * BB_D_INT * VOLUME4 * pisq8**2.
```

The anisotropic U branches (lines ~726–730) are changed analogously.
Lines for H_UQ (occ¹) and H_QQ (occ⁰) are correct as-is and are not changed.

### `subag_scale_hessian.f` (lines 2632–2633)

Used when fast tabulation is not active (HDIAG_R path).

```fortran
! Before:
HXX1 = OCCUP2*HXX1*CC2
HUU1 = OCCUP2*HUU1*CC4

! After:
HXX1 = OCCUP(IA)*HXX1*CC2
HUU1 = OCCUP(IA)*HUU1*CC4
```

`OCCUP2 = OCCUP(IA)*OCCUP(IA)` is retained because it is still used for the
occupancy shift curvature (H_QQ) elsewhere in the subroutine.

## Observed effect (k=48 test case, 1AHO)

| Metric | Original (occ²) | Fixed (occ¹) |
|--------|----------------|--------------|
| Actual X-ray weight (at convergence) | ~2.3 | ~0.75 |
| rmsBond | 0.012 Å | 0.006 Å |
| Zbond | ~1.0 | ~0.5 |
| Rfree (60 cycles, weight matrix 2) | 3.77% | 4.83% |

The lower Rfree in the original is because SCALXRAY is inflated ~k× (over-weighting
X-ray data).  The fixed version needs `weight matrix` ~3–5× higher to match the
original's actual X-ray weight.  The geometry improvement (rmsBond, Zbond) is real.

## Source files

Refmac5 source tree: `/programs/ccp4-8.0-src/checkout/refmac5.8/`

The files in this repo are the **fixed** versions.  The source tree has been
reverted to the originals for stability; apply the diff from this repo when
ready to test.

## Building

See `CLAUDE.md` for full environment details.  Short version — rebuild on
octamus1 (CentOS 7) after applying source changes:

```tcsh
ssh octamus1 'sh /programs/ccp4-8.0-src/builddir/refmac5.8/restore_ccp4src.sh'
cp /programs/ccp4-8.0-src/builddir/refmac5.8/refmac5 /programs/ccp4-8.0/bin/refmac5-newhess
```

The installed binary (`/programs/ccp4-8.0/bin/refmac5-newhess`) works after
sourcing `/programs/ccp4-8.0/bin/ccp4.setup-csh`.  RPATH is embedded so no
`LD_LIBRARY_PATH` override is needed.
