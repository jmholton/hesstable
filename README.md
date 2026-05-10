# hesstable — Proposed Hessian modification for multi-conformer refinement in Refmac5

We are writing to share an observation about Refmac5 behaviour when refining
structures with many alternate conformers at low occupancy, and to propose a
small modification that we have found helpful.  We greatly appreciate the work
that goes into Refmac5 and hope this is useful.

## Observation

When refining a structure with k alternate conformers each at occupancy occ = 1/k,
Newton-Raphson coordinate and B-factor shifts grow in proportion to 1/occ.  For
k = 48 conformers (occ ≈ 0.021) this means shifts are approximately 48× larger
than expected, leading to refinement instability.

**The likely cause**: the X-ray Hessian diagonal (curvature) scales as occ², while
the gradient scales as occ¹, so the shift = grad/curv ∝ 1/occ.  We believe the
occ² scaling arises from the finite-difference approximation used in normal-matrix
accumulation; the physically correct curvature for a partially-occupied atom should
scale as occ¹.

A secondary consequence: SCALXRAY = GEOMDIAG / XRAYDIAG.  With an occ² Hessian,
XRAYDIAG ∝ 1/k for k equal-occ conformers, inflating SCALXRAY ~k-fold and
over-weighting X-ray data relative to geometry restraints.

## Proposed modification

We found that changing the Hessian diagonal from occ² to occ¹ in two code paths
resolves the instability.  The changes are minimal and do not affect any other
part of the normal-matrix calculation.

### `fast_hessian_tabulation.f` (lines 722, 724)

Used when the fast tabulation approximation is active.

```fortran
! Current:
H_XX  = OCCUP_mod(ATOM_IND,im)**2 * PP_D_INT * VOLUME4
H_UU(1) = OCCUP_mod(ATOM_IND,im)**2 * BB_D_INT * VOLUME4 * pisq8**2.

! Proposed:
H_XX  = OCCUP_mod(ATOM_IND,im) * PP_D_INT * VOLUME4
H_UU(1) = OCCUP_mod(ATOM_IND,im) * BB_D_INT * VOLUME4 * pisq8**2.
```

The anisotropic U branches (lines ~726–730) are modified analogously.
Lines for H_UQ (occ¹) and H_QQ (occ⁰) appear correct as-is and are not changed.

### `subag_scale_hessian.f` (lines 2632–2633)

Used when fast tabulation is not active (HDIAG_R path).

```fortran
! Current:
HXX1 = OCCUP2*HXX1*CC2
HUU1 = OCCUP2*HUU1*CC4

! Proposed:
HXX1 = OCCUP(IA)*HXX1*CC2
HUU1 = OCCUP(IA)*HUU1*CC4
```

`OCCUP2 = OCCUP(IA)*OCCUP(IA)` is retained because it is still used for the
occupancy shift curvature (H_QQ) elsewhere in the subroutine.

## Results (k=48 test case, 1AHO)

We tested two scenarios: refining the exact data-generating model (`gt48`), and
refining a real starting model against real observed data (`vs_real`).  Both use
`weight matrix 2`, `scpart 1` (Fpart/PHIpart columns), no shift damping.

### gt48: ground-truth model vs. synthetic Fpart data

Starting from the exact model used to generate the partial-structure factors
(R ≈ 0.79%).  Ideally R should remain near 0.79% and coordinates should not move.

| Hessian | Cycle 1 | Peak | After 50 cycles |
|---------|---------|------|-----------------|
| occ² (current) | Rwork 0.79% | **47% at cycle 26** | bouncing 17–25% |
| occ¹ (proposed) | Rwork 0.79% | < 2% throughout | stable, ~2% (400+ cycles) |

With the current Hessian, the perfect starting model deteriorates within ~15 cycles.
Coordinate shifts grow from 0.003 Å/cycle to 0.18 Å/cycle by cycle 12.  With the
proposed modification, shifts decrease monotonically (0.002 Å → 0.0003 Å) as
expected for a well-behaved refinement.

### vs_real: real starting model vs. real data

Starting from a model at Rwork/Rfree = 8.23/10.91%.

| Hessian | Cycle 1 | Cycle 7 | Cycle 15 | Converged |
|---------|---------|---------|----------|-----------|
| occ² (current) | 8.23/10.91% | 8.75/11.37% | **38.7/40.6%** | bouncing 15–24% (never) |
| occ¹ (proposed) | 8.23/10.91% | 8.31/10.91% | 8.40/10.92% | **8.56/11.02%** (cycle 373) |

With the current Hessian, bond-length RMS deviation (rmsBond) reaches **0.24 Å** by
cycle 35 (ideal ≈ 0.012 Å); with the proposed modification it holds at 0.012 Å
throughout.  Positional shifts with the current Hessian grow to 0.41 Å/cycle and
never decay.

### SCALXRAY

With the proposed occ¹ Hessian, XRAYDIAG increases ~k-fold, so the actual X-ray
weight at a given nominal `weight matrix` value decreases ~k-fold compared to the
current behaviour.  To recover an equivalent X-ray contribution when using the
modified binary, `weight matrix 6–10` gives approximately the same actual weight as
`weight matrix 2` with the current binary.

## Possible connection to hydrogen refinement instability

We offer the following as speculation, but believe it is worth raising.

The shift amplification described above is not purely an occupancy effect.  The
Newton-Raphson shift scales as 1/(occ × f), where f is the atomic scattering
factor.  At low resolution f ≈ Z (the atomic number), so the amplification is
proportional to 1/(occ × Z).  This means that even at full occupancy, hydrogen
atoms (Z = 1) receive approximately 6–8× larger coordinate and B-factor shifts
than carbon, nitrogen, or oxygen atoms for exactly the same reason: the Hessian
accumulates f² (through the PP_D_INT or equivalent integral over reciprocal
space) while the gradient accumulates only f¹.  This 1/Z factor is present in
any program that uses the same style of normal-matrix accumulation, and it is
independent of the occupancy issue discussed above.

We therefore conjecture that the long-standing difficulty with hydrogen atom
refinement in crystallographic software generally — not only in Refmac5 — may
have the same root cause.  In multi-conformer structures the two factors
compound: hydrogen atoms at occ = 1/k receive shifts amplified by k/Z relative
to a fully-occupied heavy atom.  Whether this is the dominant source of
instability, or whether improved preconditioning or per-element shift scaling
could mitigate it, we leave as an open question for those with deeper knowledge
of the implementations.

## Source files

The modified versions of the two source files are in this repository.  A diff
against the current Refmac5 source illustrates the changes concisely.

## Example

The `example/` directory contains the input PDB and MTZ files used to generate
the divergence statistics reported above, along with two short driver scripts
(`run_gt48.sh`, `run_vs_real.sh`) that reproduce the gt48 and vs_real cases.
See `example/README.md` for details.

## Building

Apply the changes from this repo to the Refmac5 source tree and rebuild with the
standard CCP4 build system.  The two files to replace are
`fast_hessian_tabulation.f` and `subag_scale_hessian.f`.
