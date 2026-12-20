# Luminal TAL–Einstein–Aether Vacuum Black Holes: Universal Horizons, EHT Shadows & Quasinormal Ringdown Modes (EN / HU)

© 2026 David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

---

## English Overview

This self-contained, reproducible computational relativity package derives from first principles, numerically solves, and independently cross-checks the static spherically symmetric vacuum black-hole (BH) sector of luminal Time Attraction Law (TAL)–Einstein–Aether gravity ($c_{13} = c_1 + c_3 = 0 \Rightarrow c_T = 1$, $\alpha_2 = 0 \Rightarrow c_2 = c_{14}/(1 - 2c_{14})$, $c_{14} \in [0, 0.5)$):

1. **Module A (`code/derive_bh_aether.py`):** First-principles 4D covariant SymPy derivation in Eddington–Finkelstein coordinates (18/18 verified identities in `results/symbolic_checks.json`), proving $s_0^2 \equiv 1$ ($r_{s0} \equiv r_{\rm MH}$), vacuum conformal scalar no-hair ($\Box\phi = 0 \Rightarrow \phi = \text{const}$), $c_1$-independence, common horizon regularity factor $P_{\rm reg} = 0$, universal horizon condition $e a^2 = -1$, and exact cubic asymptotic metric $-g_{tt} = 1 - 2M/r - (c_{14}/48)(2M/r)^3 + O(r^{-4})$. Exports CSE-optimized numerical kernels to `code/tal_bh_kernels.py`.
2. **Module B (`code/solve_bh_metric_and_shadow.py`):** Exact nonlinear horizon-regular shooting across $c_{14} \in [0, 0.45]$ (`results/bh_metric_shadow.json`, `results/bh_profiles.npz`), verifying Schwarzschild recovery ($< 4.2 \times 10^{-8}$) and exact $O(c_{14})$ linearized slope ($3.51 \times 10^{-5}$), tracking metric horizon $r_{\rm MH}/M$, universal horizon $r_{\rm UH}/M$, Hawking temperature $T_H/T_{H,\rm GR}$, photon sphere $r_{\rm ph}/M$, ISCO $r_{\rm ISCO}/M$, and EHT shadow bounds (`Sgr A*`, `M87*`).
3. **Module C (`code/solve_bh_qnm.py`):** Fundamental ($\ell = 2, 3$; $n = 0$) quasinormal modes for $s = 0, 1, 2$ by two independent methods: 6th-order Padé(3,3)-WKB (Fock-space Rayleigh–Schrödinger series) and 1+1D Gundlach–Price–Pullin characteristic null-grid time-domain Prony extraction (`results/bh_qnm_results.json`, `results/td_waveforms.npz`), with explicit decoupled-aether caveat for $s = 2$ and unified multi-regime bounds.
4. **Dual-Solver Cross-Check (`code/crosscheck_dual_solver.py`):** Independent `DOP853` ($r_{\rm max}=300$) vs `Radau` ($r_{\rm max}=450$) metric verification ($\le 4.71 \times 10^{-8}$) and Padé(3,3)-WKB6 vs 1+1D GPP TD-Prony QNM verification ($\le 0.100\%$ in $\omega_R$, $\le 0.283\%$ in $\omega_I$).

### Quick Verification (from a clean extraction)

```bash
sha256sum -c SHA256SUMS.txt
python3 verify_package.py
```

To regenerate all numerical results and figures from scratch:

```bash
python3 run_all.py
```

---

## Magyar összefoglaló

Ez az önállóan futtatható, reprodukálható számításos relativitáselméleti csomag első elvekből vezeti le, oldja meg numerikusan és ellenőrzi kettős solverrel a luminális Idővonzás Törvénye (TAL)–Einstein–éter gravitáció ($c_{13}=0$, $\alpha_2=0 \Rightarrow c_2=c_{14}/(1-2c_{14})$, $s_0^2 \equiv 1$) statikus, gömbszimmetrikus vákuum fekete-lyuk szektorát:

- **A modul (`code/derive_bh_aether.py`):** 18/18 igazolt SymPy azonosság (`results/symbolic_checks.json`) és CSE-optimalizált numerikus kernelek (`code/tal_bh_kernels.py`).
- **B modul (`code/solve_bh_metric_and_shadow.py`):** Egzakt nemlineáris fekete-lyuk megoldások $c_{14} \in [0, 0.45]$ tartományon, univerzális horizont ($r_{\rm UH}/M$), Hawking-hőmérséklet ($T_H/T_{H,\rm GR}$) és EHT-árnyék (`Sgr A*`, `M87*`) összevetés.
- **C modul (`code/solve_bh_qnm.py`):** Kvázinormális módusok ($s=0,1,2$; $\ell=2,3$; $n=0$) két független módszerrel (6.-rendű Padé(3,3)-WKB és 1+1D GPP időtartományi Prony), valamint többtartományos $c_{14}$ korláttábla.
- **Kettős solveres ellenőrzés (`code/crosscheck_dual_solver.py`):** `DOP853` vs `Radau` ($\le 4.71\times 10^{-8}$) és Padé-WKB vs TD-Prony ($\le 0.100\%$ $\omega_R$-ben, $\le 0.283\%$ $\omega_I$-ben).

Futtatás tiszta kicsomagolásból: `sha256sum -c SHA256SUMS.txt && python3 verify_package.py`.
