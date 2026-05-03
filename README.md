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

Two experiments are shown: refining the exact data-generating model (`gt48`), and
refining a real starting model against real observed data (`vs_real`).  Both use
`weight matrix 2`, `scpart 1` (Fpart/PHIpart columns).  No shift damping.

### gt48: ground-truth model vs. synthetic Fpart data

Starting from the exact model used to generate the partial-structure factors
(R ≈ 0.79%).  Ideally Rfree should stay near 0.79% and coordinates should not move.

| Hessian | Cycle 1 | Peak divergence | After 50 cycles |
|---------|---------|-----------------|-----------------|
| occ² (original) | Rwork 0.79% | **47% at cycle 26** | bouncing 17–25% |
| occ¹ (fixed) | Rwork 0.79% | < 2% throughout | stable, ~2% (400+ cycles) |

The original Hessian destroys the perfect model within ~15 cycles.  Coordinate shifts
grow from 0.003 Å/cycle initially to 0.18 Å/cycle by cycle 12.  The fixed Hessian
maintains monotonically decreasing shifts (0.002 Å → 0.0003 Å) throughout.

### vs_real: real starting model vs. real data

Starting from a model at Rwork/Rfree = 8.23/10.91%.

| Hessian | Cycle 1 | Cycle 7 | Cycle 15 | Converged |
|---------|---------|---------|----------|-----------|
| occ² (original) | 8.23/10.91% | 8.75/11.37% | **38.7/40.6%** | bouncing 15–24% (never) |
| occ¹ (fixed) | 8.23/10.91% | 8.31/10.91% | 8.40/10.92% | **8.56/11.02%** (cycle 373) |

rmsBond (bond-length RMS deviation) with the original Hessian reaches **0.24 Å** by
cycle 35 (ideal ≈ 0.012 Å); the fixed version holds at 0.012 Å throughout.
Positional shifts with the original grow to 0.41 Å/cycle and never decay.

### SCALXRAY renormalization

`SCALXRAY = GEOMDIAG / XRAYDIAG`.  With occ² Hessian, `XRAYDIAG ∝ 1/k` for k equal-occ
conformers, inflating SCALXRAY ~k-fold.  The fixed version reduces the actual X-ray
weight ~3–5× at the same nominal `weight matrix` value, which explains the lower
observed Rfree in the original at the same nominal weight: the original over-weights
X-ray data by ~48×.  The fix corrects this automatically; to match the original's
actual X-ray contribution, use `weight matrix 6–10` with the fixed binary.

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
