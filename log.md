# Chronological Work Log — PC-000041

1. **Specification & verifier inspection:** Read the problem statement, `problem.yaml`, `records.json`, and `check.py`. Confirmed the benchmark objective is active source valence (maximization), with published baseline and record **4** (Guedes et al. 2025, `DOI:10.1103/hjdk-kdhk`), and that certifying the fixed five-valent transition (`graph: "five"`) achieves milestone `L3` (`improves_record: true`, score `5`).

2. **Literature verification:** Opened and inspected the primary sources directly:
   - `arXiv:2412.20272` (Guedes et al., full HTML text): confirmed complete analytic derivations cover 3-valent (Sec. VI) and 4-valent (Sec. VII) vertices only, with zero 5-valent evaluations.
   - `GC_canonicalLQG.nb` (Guedes et al. companion notebook): inspected `Out[41]` and `Out[42]`, finding $-\mathrm{i}(2 - 6^{1/4} + \sqrt{5}\,6^{1/4}) / (4\sqrt{2}\,3^{1/4})$.
   - `arXiv:gr-qc/9606089` (Thiemann, QSD), `arXiv:gr-qc/0405060` (Brunnemann & Thiemann, volume spectrum), `arXiv:gr-qc/0607100` (Giesel & Thiemann, AQG II), `arXiv:1012.3832` (Borja et al.), and `arXiv:2604.14067` (Sahlmann & Sherif).

3. **First-principles SU(2) recoupling derivation:**
   - Derived the Haar projection weight $\sqrt{2}\,\sigma_{23k}$ and the central loop tensor $M_{ba}$ from $U^{-1}_{ab} = E_{a,-a}E_{b,-b}U_{-b,-a}$.
   - Derived a completely magnetic-index-free gauge-invariant intertwiner solver (**Method A**) using Racah $6j$ leg-swap matrices, the commutator identity $q_{ijk}/\mathrm{i} = \frac{1}{4}[J_{ij}^2, J_{jk}^2]$, Brunnemann–Thiemann $6j$-free cross-checks, closed-form single-leg spin-$\frac12$ insertion factors, and two-leg SU(2)-invariant spin-$\frac12$ bridge $6j$ theorems (`bridge_I_factor` and `bridge_II_factor`).
   - Built an independent magnetic-index solver (**Method B**) from Racah's exact factorial Clebsch–Gordan formula and explicit ladder operators $J_z, J_\pm$.

4. **Exact computation, cross-verification, and theoretical analysis (`solve_and_prove.py`):**
   - Verified 100% block-by-block algebraic agreement between Method A and Method B on all intermediate blocks of both `four` and `five`.
   - Verified exact unitarity of all permutation matrices, skew-symmetry of $Q/\mathrm{i}$, Brunnemann–Thiemann identity on every grasped triple, idempotency/orthogonality/reconstruction of all spectral projectors, and Hermiticity of $\hat{C}_v$.
   - Verified squarefree prime factorizations: $41$ (prime), $75489 = 3 \times 25163$, $90609 = 3 \times 30203$.
   - Verified exact symbolic calibration on `four`: $(A_{\text{four}}/3) / (\text{Out[41]}/\mathrm{i}) = 6^{1/4}$.
   - Proved the $(1 \leftrightarrow 4)$ parity kernel theorem on `four`, the exact $(1 \leftrightarrow 4)$ destructive cancellation ($+4/7 - 4/7 = 0$ at $\lambda=35/4$) and volume-free sum rule ($-1/2 + 1/2 = 0$) on `five`, and classified all four $(j_2', j_3') \in \{0,1\}^2$ arc channels at the five-valent vertex.
   - Certified $A_{\text{five}} \in [-1.825148265736307\ldots, -1.825148265736307\ldots]$ (width $2.77 \times 10^{-38}$) via 128-bit dyadic interval arithmetic and emitted `submission/transition.json` (2,187 bytes).

5. **Isolated official checker verification & cleanup:**
   - Copied the official checker into a fresh `/tmp/pc41-check` directory and executed `python3 -I check.py submission`, recording the exact verbatim verdict in `check_output.txt`: `valid=true`, `level="A"`, `milestone="L3"`, `objective=5`, `score=5`, `improves_record=true`.
   - Removed any `__pycache__` and temporary scratch files, and audited all deliverables for zero sensitive/leak strings.
