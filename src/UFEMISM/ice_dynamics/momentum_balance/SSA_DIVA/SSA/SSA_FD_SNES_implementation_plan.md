# SSA_FD_SNES solver: status and plan

## Purpose

`SSA_FD_SNES` is a momentum-balance solver for the SSA that keeps the existing
finite-difference (FD) discretisation of the `SSA` solver, but replaces its
hand-rolled viscosity (Picard) iteration with a PETSc `SNES` Newton solve using
an **analytic Jacobian**. Selected with

```
choice_stress_balance_approximation = 'SSA_FD_SNES'
```

It shares the assembly of the linearised SSA/DIVA (PETSc block matrices; see
"Assembly" below) with the `SSA`, `DIVA` and hybrid DIVA/BPA solvers; their
own (Picard) iteration is unaffected.

## Status

**Working, in `main`.** Converges quadratically on MISMIP_mod and is covered by
the integrated test `integrated_test_SSA_notime_MISMIP_mod_full`
(`config_SSA_FD_SNES.cfg`, run next to `config_SSA.cfg` by `test_script.csh`),
which passes on the current code (after the sliding-law refactor, #867).

Limitations:

- SSA only (no DIVA yet).
- Sliding-law Jacobian term implemented for **Zoet-Iverson only**; for any
  other `choice_sliding_law`, its `calc_dbeta_a_duv_base_a` is still a stub that
  crashes.
- All PETSc objects are rebuilt on every solve.

## Formulation

The FD SSA fixed point is `F(u) := A(u) u - b(u) = 0`, where `A(u)`, `b(u)` are
exactly the linear system the `SSA` solver assembles per viscosity iteration
(`N = eta(u) H` on the a-grid, `beta_b(u)` on the b-grid). SNES solves this with
`SNESNEWTONLS` and the analytic Jacobian

```
J = A(u) + d/du[A(u)] u
```

i.e. the frozen-coefficient ("Picard") operator plus the coefficient-derivative
term, which has three contributions:

| Contribution | Physics | Routine |
| --- | --- | --- |
| `N`'s own dependence on `u` | flow law (shear-thinning), "coef_map" part of the viscosity term | `calc_Jacobian_contribution_N` |
| `dN/dx`, `dN/dy`'s dependence on `u` | flow law (shear-thinning), "coef_ddx/ddy" part | `calc_Jacobian_contribution_N_gradients` |
| `beta_b`'s dependence on `u` | sliding law (Zoet-Iverson) | `calc_Jacobian_contribution_friction` (the SSA-specific part: `M_map_a_b *`, sub-grid friction scaling, row scalars `-u`, `-v`), using the sliding law's `calc_dbeta_a_duv_base_b` (independent of the approximation) |

Both viscosity contributions chain through the same per-vertex factors
(`calc_viscosity_derivative_factors`), `dN_a/d(strain rates) = max(0.1, H) *
deta/d(eps_sq) * d(eps_sq)/d(strain rates)`, whose pieces come from three places:
`deta/d(eps_sq)` from the flow law (`calc_deta_depsilon_sq_vav_a`, zero where
eta is limited), `d(eps_sq)/d(strain rates)` from the definition of the
effective strain rate (`calc_depsilon_sq_dstrain_rates`), and `max(0.1, H)`
from the SSA's `N = eta * H`. The solver itself contains no flow-law-specific
code, so any flow law that implements `calc_deta_depsilon_sq_vav_a` works.

The full derivation is in
[`SSA_FD_SNES_jacobian_derivation.tex`](SSA_FD_SNES_jacobian_derivation.tex)
(build with `pdflatex`, run twice).

**Non-dimensionalisation.** The SNES unknown is `u_hat = u / velocity_scale` and
the residual is `f_hat = (A u - b) / stress_scale` (`velocity_scale = 1e3`
m/yr, `stress_scale = 1e5` Pa); the Jacobian is scaled by
`velocity_scale / stress_scale`. This is required: without it the residual
does not decrease monotonically.

## Implementation

### Code map

| File | Contents |
| --- | --- |
| [`momentum_balance_solver_SSA_FD_SNES.f90`](momentum_balance_solver_SSA_FD_SNES.f90) | `type_momentum_balance_solver_SSA_FD_SNES` (extends `type_momentum_balance_solver_SSA`); driver `solve_SSA_FD_SNES`; `bind(C)` residual/Jacobian callbacks; `build_SSA_FD_SNES_jacobian_petsc` and the three Jacobian contributions; `bind(C)` interfaces to `SNESSetFunction`, `SNESSetJacobian`, `SNESKSPSetUseEW`, `SNESGetConvergedReason` |
| [`solve_linearised_SSA_DIVA_infinite_slab.f90`](solve_linearised_SSA_DIVA_infinite_slab.f90) | submodule of `momentum_balance_solver_SSADIVA`, shared with the `SSA`, `DIVA` and hybrid DIVA/BPA solvers: `solve_SSA_DIVA_linearised` (used by `SSA`/`DIVA`), `assemble_SSA_DIVA_linearised_matrix_eq` (Picard operator + `b`) and its steps `build_SSA_DIVA_stiffness_blocks_petsc`, `calc_load_vector_and_initial_guess`, `insert_boundary_conditions` (with `insert_SSA_DIVA_BC_rows` / `insert_SSA_DIVA_BC_row`), `combine_uv_blocks_interleaved` |
| [`momentum_balance_solver_SSADIVA.f90`](momentum_balance_solver_SSADIVA.f90) | interfaces / type-bound bindings for the above; the index functions `tiuv2n`, `n2ti`, `n2uv` |
| [`sliding_laws_basic.f90`](../sliding_laws/sliding_laws_basic.f90) and the individual sliding laws | `atype_sliding_law%calc_dbeta_a_duv_base_b` (non-deferred): `dbeta_a/d{u,v}_b = diag( dbeta_a/d{u,v}_a) * M_map_b_a` (nV x nTri PETSc matrices); deferred `calc_dbeta_a_duv_base_a`: the diagonals `dbeta_a/d{u,v}_a` (nV vectors), implemented per law (only Zoet-Iverson so far; the others are stubs that set NaN and crash) |
| [`flow_laws_basic.f90`](../../rheology/flow_laws_basic.f90), [`flow_law_Glen.f90`](../../rheology/flow_law_Glen.f90) | `atype_flow_law%calc_deta_depsilon_sq_vav_a` (deferred): `deta_vav_a/d(eps_sq_vav_a)`, consistent with `calc_effective_viscosity_vav_a` including its limits; Glen: `m * eta / (eps_sq + eps_sq_0)`, zero where eta is limited |
| [`momentum_balance_solver_basic.f90`](../basic/momentum_balance_solver_basic.f90) | `calc_effective_strain_rate_squared` and its partial derivatives `calc_depsilon_sq_dstrain_rates` (both `nopass`, shared by all solvers) |
| [`momentum_balance_solver_SSA.f90`](momentum_balance_solver_SSA.f90) | parent type; `calc_effective_viscosity` (stores the effective strain rate `epsilon_sq_vav_a`, reused by the Jacobian) and `calc_applied_basal_friction_coefficient` are `public` for reuse |
| [`momentum_balance_solver_main.f90`](../momentum_balance_solver_main.f90) | `'SSA_FD_SNES'` registered in `create_momentum_balance_solver` |
| `src/UPSY/basic/petsc/petsc_basic.f90`, `petsc_matrices.f90` | `solve_matrix_equation_PETSc` (solve with a PETSc `Mat`) made `public`; general matrix helpers `combine_diag_scaled` (`B = s diag(v) A`), `add_diag_scaled` (`A = A + s diag(v) B`), `add_to_diagonal` (`A = A + s diag(v)`) |
| `src/UPSY/basic/model_configuration/model_configuration_type_and_namelist.f90` | `SSA_FD_SNES_snes_rtol` / `_snes_abstol` (both `1e-3`), `_snes_maxits` (`50`), `_use_EW` (currently unused) |
| `automated_testing/UFEMISM/integrated_test_SSA_notime_MISMIP_mod_full/` | `config_SSA_FD_SNES.cfg`, `test_script.csh` |
| `ice_velocity_model_basic.f90`, `grid_output_files.f90`, `mesh_output_files.f90` | `'SSA_FD_SNES'` in the b-grid `select case` groups (velocities on triangles, like `SSA`) |

The type overrides only `get_momentum_balance_solver_name` and
`run_momentum_balance_solver`; `allocate` / `deallocate` / `initialise` /
`remap` / restart files are inherited from `SSA`. The new non-PETSc state is the
callback context (`p_ice`, `p_geom`, `p_bed_roughness`) and the
`BC_prescr_*_applied` arrays.

### Driver (`solve_SSA_FD_SNES`)

1. Driving stress (once per solve); publish the callback context via the
   module pointer `SSA_FD_SNES_active_solver` (a polymorphic `self` can't go
   through `c_loc`).
2. **Picard warm start**: 5 relaxed Picard iterations (`visc_it_relax`,
   inner solve with `stress_balance_PETSc_KSPtype` / `_PCtype`), to move off
   `u = 0` where the velocity-weakening sliding law is nearly
   non-differentiable and Newton cannot start. Note that the warm start
   (`solve_SSA_DIVA_linearised_warm_start`) never updates `u_vav_b_prev`, so
   `relax_viscosity_iterations` relaxes towards whatever `u_vav_b_prev` holds
   (zero, unless set by a restart or remap), not towards the previous Picard
   iterate - see open work.
3. Assemble the initial Jacobian and initial guess; create the SNES
   (`SNESNEWTONLS`, tolerances from `SSA_FD_SNES_snes_*`).
4. Inner linear solve: **direct LU** (`KSPPREONLY` + `PCLU`, MUMPS on >1 rank).
   The analytic Jacobian is too stiff for gmres+bjacobi, which gives poor
   Newton directions.
5. `SNESSolve`. Newton bottoms out at a residual noise floor (~1e-3) set by
   the non-smooth `eta` min/max, friction and `max(0.1, H)` clamps, where the
   line search fails (reason `-6`). That is accepted if
   `||F_hat|| < SSA_FD_SNES_resid_floor` (`1e-1`, a module parameter); any
   other negative reason crashes.
6. Unpack, `apply_velocity_limits` (post-solve only; kept out of the Newton
   loop), destroy all PETSc objects.

The residual and Jacobian callbacks each unpack `x`, call
`update_SSA_coefficients_from_velocity` (strain rates, `eta`/`N` with fixed
`Glens_flow_law_epsilon_sq_0`, `beta_b`; no relaxation or velocity limits) and
reassemble from scratch.

### Assembly (PETSc block matrices, shared with SSA / DIVA / hybrid DIVA/BPA)

- **Numbering.** Interleaved per triangle: u and v of triangle `ti` in global
  rows/columns `2*ti-1` and `2*ti` (1-based; minus 1 in PETSc's 0-based
  indexing). The translation is done by the elemental type-bound functions
  `tiuv2n( ti, uv)`, `n2ti( n)` and `n2uv( n)` of
  `atype_momentum_balance_solver_SSADIVA` (which replaced the mesh's
  `tiuv2n` / `n2tiuv` tables). Each process owns a contiguous range of
  triangles, so its rows are contiguous too. Local load/solution arrays are
  indexed with `tiuv2n`, i.e. bounds `tiuv2n( ti1,1):tiuv2n( ti2,2)`.
- **Picard operator** (`assemble_SSA_DIVA_linearised_matrix_eq`), in four steps:
  1. `build_SSA_DIVA_stiffness_blocks_petsc` builds the four `nTri x nTri`
     blocks (Auu, Auv, Avu, Avv) as
     `sum_k s_k diag(coefficient_k) * shared_operator_k` from the five b->b FD
     operators (`M2_ddx_b_b`, `M2_ddy_b_b`, `M2_d2dx2_b_b`, `M2_d2dxdy_b_b`,
     `M2_d2dy2_b_b`) and `N`, `dN/dx`, `dN/dy`, using the UPSY helpers
     `combine_diag_scaled` / `add_diag_scaled`; the `-beta_b` (`-beta_eff` in
     the DIVA) diagonal goes on Auu / Avv with `add_to_diagonal`.
  2. `calc_load_vector_and_initial_guess`: `b = -tau_d` and the current
     velocity as initial guess, both indexed with `tiuv2n`.
  3. `insert_boundary_conditions`: `MatZeroRows` clears the rows of the
     boundary-condition triangles (prescribed velocities, domain border) in all
     four blocks (collective, so called on every process); then
     `insert_SSA_DIVA_BC_rows` picks the boundary condition per triangle
     (`'prescribed'` where `BC_prescr_mask_b == 1`, otherwise the
     `C%BC_{u,v}_{north,east,south,west}` choice for its border) and
     `insert_SSA_DIVA_BC_row` inserts the row into Auu (u) or Avv (v), with plain
     triangle-index columns, and sets `b`. None of the boundary conditions couple
     u to v, so Auv / Avu stay zero on these rows. Supported: `prescribed`,
     `infinite` (average of the `TriC` neighbours), `zero`,
     `periodic_ISMIP-HOM`, `infinite_SSA_icestream` (the latter two prescribe u
     and set v = 0).
  4. `combine_uv_blocks_interleaved` combines the blocks with `MatCreateNest`,
     using strided index sets (u -> `tiuv2n( ti,1) - 1`, v -> `tiuv2n( ti,2) - 1`),
     and flattens the result with `MatConvert(..., MATAIJ, ...)`.
- **Jacobian terms.** Built as chained matrix products (`MatMatMult`) of the
  shared a<->b operators, e.g. for the viscosity terms
  `G_u = diag(gxx) M_ddx_b_a + diag(gsh) M_ddy_b_a` (= `dN_a/du`, with the
  per-vertex factors from `calc_viscosity_derivative_factors`, see
  Formulation) and `Row_u * G_u` etc.; for friction `dbeta_b/du_b = M_map_a_b * dbeta_a/du_b`,
  where the sliding law provides `dbeta_a/du_b = diag( dbeta_a/du_a) * M_map_b_a`,
  then scaled with the row scalars `-u * fr`, `-v * fr`. Each
  contribution goes through `combine_uv_blocks_interleaved` and
  `zero_BC_rows_in_jacobian_term` (`MatZeroRows`: the term is zero on BC
  rows), then is `MatAXPY`-ed onto the Picard operator in
  `build_SSA_FD_SNES_jacobian_petsc`. PETSc handles all distributed
  communication, so no full-mesh gathers are needed.

## Validation done

- `bind(C)` interop: `||F(u0)||` from Fortran arrays and via the PETSc callback
  agree to all digits.
- Jacobian: central-difference check `J v` vs `(F(u+hv) - F(u-hv)) / 2h` at a
  non-zero base velocity, rel. error ~8e-6.
- Convergence: quadratic, e.g. `||F_hat||` 12.5 -> 8.6 -> 4.8 -> 2.0 -> 0.57 ->
  0.095 -> 0.005, converging (`SNESConvergedReason = 3`) in ~7-14 Newton
  iterations, at 1, 2 and 4 MPI ranks.
- Solution: agrees with the FD Picard solver run to convergence
  (`visc_it_nit = 2000`; it does *not* converge in the default 50) to ~4-5% RMS
  velocity, with larger local differences near the grounding line.
- Every assembly refactor (block assembly, per-rank layout, chained-product
  Jacobian, `MatZeroRows`, `MatCreateNest`, split Jacobian contributions) was
  diffed entry by entry against its predecessor: agreement exact or to
  roundoff (<= ~1e-13 absolute for `A`, ~2e-16 relative for `J`).
- Switching the `SSA` / `DIVA` solvers to the block assembly (#870): before
  the old row-by-row CSR assembly was removed, the interleaved block matrix
  (strided index sets) was diffed entry by entry against it on SSA ice stream
  (`infinite_SSA_icestream`, `zero`), ISMIP-HOM A (`periodic_ISMIP-HOM`),
  MISMIP_mod (`infinite`) and `SSA_FD_SNES` runs, at 1, 2 and 3 MPI ranks:
  identical sparsity pattern, identical load vector, matrix entries equal to
  roundoff (<= ~1e-17 relative to the largest entry). The test references
  were updated afterwards.

## Approaches tried and rejected

- **Tier 1, Picard operator as the Jacobian.** This is undamped Picard: with
  `bt` line search it fails after ~30 iterations; with damped `basic` it limit-cycles
  after ~5 orders of reduction.
- **Tier 2, JFNK (matrix-free `J v`, Picard operator as preconditioner).** Picard rate,
  then stalls around `||F_hat|| ~ 1`. Matrix-free `J v` has only a few correct digits
  because the FD residual is non-smooth (clamps), so GMRES cannot resolve the true
  Newton step.

Hence the analytic Jacobian.

## Open work

Roughly in priority order.

1. **Other sliding laws.** The friction term is split between the sliding
   law (`calc_dbeta_a_duv_base_a`: `dbeta_a/d{u,v}_a` on the vertices,
   independent of the approximation) and the solver
   (`calc_Jacobian_contribution_friction`: the approximation-specific chain; a
   DIVA or BPA Jacobian gets its own version, using the same sliding-law
   derivative). What remains is implementing `calc_dbeta_a_duv_base_a` for the
   other laws, all of the form `dbeta_a/du_a = dbeta/d|u| * u_a / |u|` with the
   regularised `|u|` (`calc_uabs_base_a_regularised`):
   - Weertman, Budd, Coulomb (`beta = tau_c / |u|`), Tsai2015, Schoof2005:
     velocity-dependent, need `dbeta/d|u|`. Tsai2015 has a `min()` of two
     branches: differentiate the active one.
   - idealised: the SSA ice stream case is Coulomb-like (`tau_c / |u|`); the
     ISMIP-HOM C/D cases don't depend on velocity (derivative zero).
   - no_sliding: never reached (the SNES solver returns early), so the crash is
     fine; zero would also do.
   Also:
   - zero the derivative where `min(C%slid_beta_max, beta)` is active (harmless
     at the default `1e20`, but inconsistent);
   - Zoet-Iverson still computes its own regularised `|u|` rather than calling
     `calc_uabs_base_a_regularised` (same result, duplicated formula).
2. **Grounding-line discrepancy** (~5% RMS vs converged Picard, larger near the
   GL). Probably the clamp noise floor; confirm on a smoother case.
3. **Config clean-up.** `SSA_FD_SNES_use_EW` and the `snes_ksp_set_use_ew`
   interface are unused (direct solve): remove, or keep for an iterative
   option. Candidate new knobs: warm-start iteration count (hard-coded 5),
   LU vs iterative inner solve, `SSA_FD_SNES_resid_floor` (module parameter).
4. **Performance.**
   - Residual and Jacobian callbacks both reassemble at the same `x` in each
     Newton step; cache coefficients/`A`/`b` per iterate.
   - Shared FD operators are converted with `mat_CSR2petsc` on every call, and
     `gxx`/`gsh`/`gyy` are computed twice (once per viscosity contribution).
   - Persistent SNES / matrices with fixed sparsity, rebuilt only on remap
     (would need `allocate` / `deallocate` / `remap` overrides).
5. **DIVA.** Hoist residual / Jacobian / driver to
   `atype_momentum_balance_solver_SSADIVA`, parameterised by two deferred
   hooks (recompute non-linear coefficients; reconstruct after the solve). The
   linear system, unknowns and BCs are already shared. The DIVA Jacobian needs
   its own derivative terms (`beta_eff`, depth-dependent viscosity). The flow
   law and sliding law derivatives can be reused as they are (the flow law
   would need an `ak` variant of `calc_deta_depsilon_sq_vav_a`); only the
   solver-side chains are DIVA-specific.
6. **Warm-start relaxation.** The warm start relaxes towards `u_vav_b_prev`,
   which it never updates (see Driver, step 2). Decide whether it should
   relax towards the previous Picard iterate instead (i.e. use the shared
   `solve_SSA_DIVA_linearised`, which stores it); this changes the SNES
   solver's results.
