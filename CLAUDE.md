# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project context

This is a crystallographic refinement investigation workspace focused on the **1/occ gradient amplification problem** in Refmac5. When a multi-conformer structure has k conformers each at occupancy occ=1/k, Newton-Raphson shifts scale as 1/occ — causing coordinate and B-factor blowout for low-occupancy atoms. The 1AHO structure (P2₁2₁2₁, 45.9×40.7×30.1 Å) with up to 48 conformers (occ≈0.02) is the test case.

See `notes_refmac_occ_gradient_overshoot.md` for the full technical analysis including source code references.

## Environment

Shell is **tcsh** throughout. Do not use `&&`, `2>/dev/null`, `2>&1`, or other bash-isms in commands. Use `;` to chain commands. Use `>& /dev/null` to suppress all output to a file, or `|&` to pipe combined stdout+stderr to another command (e.g. `make -j4 |& tail -20`). Do not use `2>&1` — invalid in tcsh.

CCP4 must be sourced before running any CCP4 tools:
```tcsh
source /global/home/groups-sw/ac_als831/ccp4-9/bin/ccp4.setup-csh
```

**Primary modified Refmac binary** (installed in ccp4-8.0, works after sourcing `ccp4.setup-csh`):
```
/programs/ccp4-8.0/bin/refmac5-newhess
```
Built on octamus1 (CentOS 7, gfortran 4.8.5), links against `/programs/ccp4-8.0-src/ccp4-dev/lib` with RPATH embedded — no `LD_LIBRARY_PATH` needed, and RPATH takes precedence over whatever `ccp4.setup-csh` sets.

The build lives at `/programs/ccp4-8.0-src/builddir/refmac5.8/refmac5`. After source changes, rebuild and reinstall:
```tcsh
ssh octamus1 'sh /programs/ccp4-8.0-src/builddir/refmac5.8/restore_ccp4src.sh'
cp /programs/ccp4-8.0-src/builddir/refmac5.8/refmac5 /programs/ccp4-8.0/bin/refmac5-newhess
```

## Running Refmac

Standard invocation pattern:
```tcsh
refmac5 XYZIN input.pdb XYZOUT output.pdb HKLIN refme.mtz HKLOUT out.mtz << EOF
LABIN FP=FP FPART1=Fpart PHIP1=PHIpart FREE=FreeR_flag
NCYC 10
weight matrix 0.1
solvent no
damp 0.1 0.1 0.1
make hout Y
make hydr Y
END
EOF
```

Key Refmac keyword notes:
- `make hydr Y` = keep H atoms from input file (NOT riding mode; they enter F_calc but are excluded from X-ray gradient unless `hydr refi` is also given)
- `make hydr A` = regenerate H geometrically each cycle (true riding)
- `hydr refi` / `hydr nore` = whether H atoms enter the normal matrix (default: `nore`)
- `scpart 1` = include partial structure contribution (Fpart/PHIpart columns)
- `damp X X X` = positional/B/occupancy damping multipliers on shifts (all default 1.0)
- `weight matrix X` = X-ray weight; "actual weight applied" printed in log = SCALXRAY (boosted by ~k² for k-conformer models)
- `occupancy refine` = refine occupancies; `occupancy bvalue exclude` = freeze B during occ refinement

The file `refmac_opts.txt` contains the current standard keyword options. `tempfilecards` contains the LABIN column assignments.

## Multi-conformer PDB format (chain_id=altloc)

The multi-conformer models use chain letters as conformer IDs (not standard altloc field). Each chain letter (A–Z, a–v for k=48) is one conformer, occ=1/k for all atoms in that chain. `gt48.pdb` is the 48-conformer ground truth. `varconf.pdb` is a variable-conformer model.

Occupancy groups for Refmac are explicit per-residue per-chain (`occupancy group id N chain X residue R`) with `occupancy group alts complete` summing conformer groups to 1.0. The `refmac_opts_occ_varconf16.txt` file contains the full occupancy group specification for the varconf model.

## Refmac source (for investigation)

Source tree: `/programs/ccp4-8.0-src/checkout/refmac5.8/`
Build dir: `/programs/ccp4-8.0-src/builddir/refmac5.8/`

Key files for the 1/occ investigation:
| File | Relevance |
|------|-----------|
| `subag_scale_hessian.f` | Gradient accumulation (line 2221: `D238 = D22*OCCUP_mod`); SCALXRAY calculation (lines 2794–2856); X-ray exclusion for mode=2 H (line 2217) |
| `fast_hessian_tabulation.f` | Hessian diagonal: H_XX ∝ occ² (line 722), H_UU ∝ occ² (line 724), H_QQ ∝ occ⁰ (line 737) |
| `hkon_secder_tch.f` | CG solver call (line 2235); shift application in `APPLY` subroutine: xyz clamp ±1 Å (line 4077), B clamp ±30 Å² (line 4159); `ATOM_REF_mod_FLAG` encoding (line 5413–5452) |
| `refi_flags.f90` | `shift_max_allow_pos = ±1.0` (line 73), `shift_max_allow_B = ±30.0` (line 74), `BResetMin = 0.5/8π²` B floor, `HYDROGEN_REFINE_FLAG` (line 60) |

**The `/programs/ccp4-8.0-src/` tree is directly mounted locally** — read and edit source files directly without SSH. SSH to octamus1 is only needed for `make` (CentOS 7 gfortran 4.8.5). `/programs/ccp4-8.0-src/` is **not** a git repo; use `find -newer CMakeLists.txt` to identify recently changed files.

The build script `/programs/ccp4-8.0-src/builddir/refmac5.8/restore_ccp4src.sh` handles cmake reconfiguration and make. Run it on octamus1 (tcsh — no `&&`, no `2>`):
```tcsh
ssh octamus1 'sh /programs/ccp4-8.0-src/builddir/refmac5.8/restore_ccp4src.sh'
```
Note: ccp4-8.0's `libccp4f.so.8.0` was compiled with a newer gfortran (libgfortran.so.5) and cannot be linked with the CentOS 7 gfortran 4.8.5 binary — use ccp4-8.0-src's libs (RPATH handles runtime resolution).

## hesstable git repo

Modified versions of the Hessian fix are stored at `git@github.com:jmholton/hesstable.git` (cloned to `./hesstable/`). The repo holds the occ² → occ¹ variants of `fast_hessian_tabulation.f` and `subag_scale_hessian.f`. The source tree at `/programs/ccp4-8.0-src/checkout/refmac5.8/` has been reverted to the original occ² form.

**Key result of the occ¹ fix**: XRAYDIAG increases ~k-fold → SCALXRAY_auto drops ~k-fold → `weight matrix 2` in the fixed version gives ~3–5× lower actual weight than `weight matrix 2` in the original. To recover equivalent X-ray weight with the occ¹ Hessian, use `weight matrix 6–10`. Geometry improves (rmsBond 0.006 vs 0.012, Zbond ~0.5 vs ~1.0) but R factors are higher at the same nominal weight.

## Convergence logs

- `test*/refmac_Rplot.txt` — one line per Refmac run (NCYC 5 per run). Columns: `n Rwork Rfree FOM LL LLfree rmsBond Zbond rmsAngle Zangle rmsChiral functionValue`
- `test*/converge1.log` — all Refmac stdout concatenated. Extract actual weights: `grep "Actual weight" converge1.log | awk '{print NR, $3}'`

## Data files

| File | Contents |
|------|----------|
| `gt48.pdb` / `gt48_water.pdb` | 48-conformer 1AHO model (ground truth) |
| `varconf.pdb` | Variable-conformer model |
| `refme.mtz` | Observed structure factors (FP, FreeR_flag) |
| `gt48_Fpart.mtz` | Partial structure factors (Fpart, PHIpart) for scpart=1 |
| `refmacout.pdb/mtz` | Current Refmac output |
| `patch.pdb` | Manually patched coordinates (Coot edits) |
| `nonzero.pdb` | Model with non-zero B floors applied |
| `minus[1-9]_refmac.pdb` | Ring-buffer of previous Refmac outputs |
