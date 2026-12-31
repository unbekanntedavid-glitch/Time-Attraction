# TAL R02a, DE7: Perturbed Israel and Einstein-Aether Junction Bookkeeping (v1.1, 2026-12-31)

- **Sole author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
- **Document type:** Report / Technical note (not peer-reviewed)
- **License:** © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
- **AI contribution statement:** Prepared with AI assistance (Grok Bot). The AI is neither an author nor a reviewer. Status: awaiting the author's audit.

## Scope and Explicit Assumptions
- Computes perturbed Israel junction quantities ([gamma_ab], [K_ab], [K], implied 8*pi*S_ab = -([K_ab] - bar_gamma_ab*[K]) for continuous induced metric, GHY jump density) and canonical Einstein-aether normal-flux jumps ([u^mu], [J^{(1..4)}_{n,mu}] with generic c1..c4 kept symbolic) on the prescribed surface r_Sigma(theta) = R_ref + eps2*xi2*P2(cos(theta)) (prescribed, not derived) in parallel for KA-2 level-1 (O(v^6, eps2^2)) and combined KA-2 level-2 x eps2 (O(v^6, s^2, eps2^1)).
- Geometric jumps on prescribed off-shell test profiles are strictly separate from solved stellar matching (no stellar BVP is solved here). GR shell-free Israel conditions do not automatically replace full Einstein-aether junction conditions, which depend on the fixed action and surface stress / surface aether-source assumptions.
- Gauss compatibility and inherited G03 are mathematical/numerical questions, not free convention choices. No branch selection, ranking, or new D-number is made; DE6/DE7 remain partially carried out and not closed; sigma_A^(3) remains open; inherited G03 remains FAIL.

## Verifiable Pre-Fixing and Running From a Clean Extraction
- Acceptance thresholds: inputs/acceptance_criteria_v1_0.json (unchanged from v1.0); its SHA-256 is recorded in inputs/acceptance_criteria_prefix_log.txt and checked on every run. The log's statement that this happened before any evaluation code existed is an author statement; see the timestamp note below.
- Run from any clean extraction directory:
    sha256sum -c SHA256SUMS_DE7_israel_v1_1
    python3 scripts/run_all.py
- Expected scripts/run_all.py exit code: 2 (700/700 subtask checks passed, 20/20 negative controls detected, inherited G03: FAIL).

## Version 1.1 corrections (author's targeted audit of v1.0, IJ-01 to IJ-03)
- v1.1 is a separate corrected copy of v1.0 (ZIP SHA-256 4179fc5e...); v1.0 is unchanged. Audit: report TAL_R02a_DE7_Israel_v1_0_celzott_audit_HU.md (SHA-256 31fb3464...), audit JSON e9d2722b297909b7cbfeea1029acb53c66c4a149fc9577cbfbb2f7a6f7d8af77.json (SHA-256 006c71b1...). Mapping: CHANGELOG_VALTOZASLISTA_DE7_israel_v1_0_to_v1_1_EN_HU.md.
- IJ-01: in general_jump the induced metric is discontinuous ([gamma_tth] v1_e0 = 1/25). Its S-labelled quantities are stored as Q-type formal diagnostics (Q_ab_pb_formal_diagnostic, Q_trace_formal_diagnostic, Q_sq_formal_diagnostic), Q_ab = -([K_ab] - ((gamma+ + gamma-)/2)[K]); they are not an Israel surface stress. The trace uses bar_gi3 = average of the two inverse induced metrics, not the inverse of the averaged metric. The name 8*pi*S_ab is kept only for continuous-induced-metric configurations (flat_limit, schwarzschild_limit, spherical_shell_exact, matched_metric) in the bare EH+GHY scope. Numeric values unchanged.
- IJ-02: the D30/E40/F60 inter-precision comparison keeps the high-precision mpmath coefficients and forms the difference in mpmath; only the summary is converted to binary64. The post-restoration negative-control guard checks finiteness and both the absolute and the scaled errors against the pre-fixed tolerances. The phrase aliasing floor reached is an interpretation, not a separately shown aliasing identification.
- IJ-03: the rational multivariate data are local jets at fixed cos(theta0)=3/5, sin(theta0)=4/5; the numeric route uses the same angle. Level-1: five configurations. Level-2: two configurations x five variations. Level-2 wired orig-tilde covariance gates: jump_gamma_pb, jump_K_ab_pb, jump_K_trace, S_ab_pb (Q_ab), S_trace (Q_trace), GHY_jump_density, J1..J4 tan_pb, J1..J4 norm. Not separate level-2 gates: S_sq (Q_sq), jump_n_dot_u, jump_Jn_u orig-tilde, and level-2 normal-tangent orthogonality.
- Pre-fixing: the criteria file inputs/acceptance_criteria_v1_0.json is unchanged (SHA-256 15283194...). The prefix log timestamp 2026-12-31T19:23:19+01:00 is 101 s earlier than the criteria fixed_at 2026-12-31T19:25:00+01:00; this metadata discrepancy is unexplained. Temporal pre-registration is an author statement. No retroactive log was created.

## File list
- README_EN.md, README_HU.md: this description in English and Hungarian
- CHANGELOG_VALTOZASLISTA_DE7_israel_v1_0_to_v1_1_EN_HU.md: changes from v1.0 to v1.1 mapped to IJ-01, IJ-02, IJ-03
- SHA256SUMS_DE7_israel_v1_1: SHA-256 of every other file in this package
- TAL_R02a_DE7_Israel_Illesztes_v1_1_EN.pdf, TAL_R02a_DE7_Israel_Illesztes_v1_1_HU.pdf: technical note
- inputs/acceptance_criteria_v1_0.json: acceptance criteria (unchanged from v1.0)
- inputs/acceptance_criteria_prefix_log.txt: SHA-256 log of the criteria file (unchanged from v1.0)
- inputs/m5d_reference_star_v1_1.json: reference star input (inherited G03)
- results/de7_israel_illesztes.json: computed results
- scripts/compute.py, scripts/verify_results.py, scripts/run_all.py: driver, verifier, end-to-end runner
- scripts/israel_level1.py, scripts/israel_level2.py, scripts/surface_fields.py, scripts/jets5.py, scripts/symbolic_israel.py: exact rational and symbolic computation
- scripts/numeric_crosscheck.py, scripts/numeric_negative.py: separate numerical route and running numeric negative controls
