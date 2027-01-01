# ERRATUM v1.0.1 (EN) — TAL R02a G03-SC Candidate Computation

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

- **Document type:** Report / Technical note (not peer-reviewed)
- **Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
- **Version / Date:** v1.0.1 — 2027-01-01
- **Corrects:** the documentation of v1.0 (ZIP `TAL_R02a_G03_SC_jeloltszamitas_v1_0_2027-01-01.zip`, SHA-256 `3c0a1b8db19316da941acef3c002df10293ebdc4529ffd9405aa0e48b9e92672`), following finding **SC-C01** (§4) of the author's targeted audit of v1.0 (2027-01-01).
- **Nature of this version:** a narrow correction of claim strength and documentation only. **No new computation was performed for v1.0.1**: no solver, runner, verifier or comparator was run.

## E1. P07: finite heuristic sensitivity diagnostic

P07 is a **finite heuristic sensitivity diagnostic**. Fulfilment of the global error-estimation requirement stays **NOT ESTABLISHED**.

Reasons recorded by the audit (SC-C01), stated factually:

1. The external basis maximum (`max_basis_norm_ext` = 1.4078767035e11, primary) is logged in the results, but it is not part of the implemented K formula, which uses only the interior basis maximum `max_basis_norm_int`.
2. The source does not derive a link between the heuristic factor K and the estimated norm of the solution operator of the interior–exterior BVP over the whole domain; the error-propagation and normalisation relation over the whole domain is not derived.
3. The results of the four background tolerances (`bg_rtol` = 3e-10, 3e-11, 3e-12, 3e-13) form a refinement table, not a Richardson error estimate. The mass differences relative to the finest row are non-monotone: about 3.28e-11 (3e-10), 3.07e-11 (3e-11), then 5.205e-10 (3e-12). No established convergence order or reliable extrapolated error can be read from them.
4. The `p05_res` argument of `run_p07_global_error_estimate` is not used in the function body, and the configuration list `p07_boost_tols` controls nothing (it is read nowhere in the runner). The residual decrease of P05 is not the same as a Richardson-type difference of state solutions.
5. The P07 `pass` condition checks only that the listed diagnostic scalars are finite. It does not examine the reliability or convergence of the error estimate.

The stored numbers stay as stored (primary environment): K = 308073.7191826453 (≈ 308073.72), estimated state quantity ê_Y = 2.9877128365e-5 (≈ 2.988e-5), κ₂(M_norm) = 5.6630775379 (≈ 5.663), κ∞(M_norm) = 12.5301764910 (≈ 12.53). These values are **not a proven error, not an error bound, and not a TAL signal**.

## E2. Historical runner flag versus audit classification

| Item | Meaning |
|---|---|
| Historical frozen runner v1.0: `P07.pass = true` (log line `P07 (PASS)`) | Literal output of the frozen runner. It means only that the listed diagnostic scalars are finite. It is kept unchanged in the stored results JSONs and logs. |
| Audit methodological classification (SC-C01) | P07 is a finite heuristic sensitivity diagnostic. Fulfilment of the global error-estimation requirement is NOT ESTABLISHED. |

The historical `P07=true` flag is **not** presented here as a passed P07 criterion, and it does not establish the global error-estimation requirement.

## E3. Unchanged statuses

- **P06: FAIL.** |ΔM|/M = 5.7310067422e-10 (5.7310e-10) in the primary environment and 5.7456509835e-10 (5.7457e-10) in both secondary environments, above the limit 1e-10.
- **P08: not evaluable** (`NOT_EVALUABLE_BASE_P02_P06_FAILED`).
- **Original G03: FAIL**, 0.0006336400706937403 > 1e-8.
- **The G03-SC candidate gate is not accepted.**
- The background-refinement M difference of about 5.2e-10 is a **diagnostic clue only**, not a proven cause of the P06 failure.
- The FAIL of the candidate run is **not a physical exclusion of TAL**.
- The candidate run outcome remains FAIL (exit code 3) in all three environments.

## E4. Unchanged computational content

The frozen runner `scripts/run_g03_sc_candidate.py` (SHA-256 `2e8f7e9e789dbb39f4ee6acfa66e72dc6a348a63d3dadc1b2ab44c8ea2f32674`), its configuration, the freeze record `results/runner_freeze_record_v1_0.json` (SHA-256 `345f009cb2bf01e6e25e79c0ed9ff27b3c4150ef31595c0e793d1375c6968e07`), the three results JSONs (`4838604e088703d0169f2aaff45e9b11209460737f7a9f442ddad2ef7c8be9d6`, `e3418f1d4d09449b22f9f9ef88d945412cf94fba5fcd62ee35834de60df3b7b6`, `86733e3a5296729b22848fc8c9ffc694e9e9d34e5c44bcea5a22d784f0694afc`), the frozen inputs and the specifications are byte-identical to v1.0. They were not modified afterwards. The clarification is given only in this erratum and in the new v1.0.1 report and READMEs.

**v1.0.1 was not re-executed.** Its computational content is byte-identical to v1.0, as shown by the hashes above.

## E5. Earlier logs

The earlier clean-extraction raw logs are kept unchanged in `historical_v1_0_logs/`. They name and belong to the **original v1.0 ZIP** (SHA-256 `3c0a1b8db19316da941acef3c002df10293ebdc4529ffd9405aa0e48b9e92672`). They are evidence for v1.0 only, **not** evidence that v1.0.1 was run. They were not regenerated. The historical log lines `P07 (PASS)` are the literal output of the frozen runner described in E2.

## E6. Note on the frozen runner's own manifest check

The frozen runner reads the manifest named `SHA256SUMS_G03_SC_jeloltszamitas_v1_0` and requires that the file set of the package directory equals the set listed there. In v1.0.1 that historical manifest is kept byte-identical, but the documentation files differ from v1.0 and new files are present. Therefore the frozen runner's built-in manifest check is expected to report a manifest set mismatch in the v1.0.1 directory. This follows from static reading of the runner; it was not tested by running it. The integrity of v1.0.1 is checked with `sha256sum -c SHA256SUMS_G03_SC_jeloltszamitas_v1_0_1`.
