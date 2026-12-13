# PC-41 (PC-000041): Exact Euclidean Hamiltonian Loop-Insertion Amplitudes at Fixed Four- and Five-Valent SU(2) Vertices

## Summary & Official Verdict

We derive and certify the exact spectral expansion of the fundamental-loop transition amplitude of the symmetrized Euclidean Hamiltonian constraint $\hat{C}_v$ (Guedes et al., 2025) at the fixed **five-valent** SU(2) spin-network vertex
$$(j_1, j_2, j_3, j_4, j_5) = \left(\tfrac12, \tfrac12, \tfrac12, \tfrac12, 2\right) \;\longrightarrow\; \left(\tfrac12, 1, 0, \tfrac12, 2\right)$$
with a spin-$\frac12$ regulator arc attached between legs 3 and 2. This advances the certified active source valence from the published four-valent benchmark (**4**) to **5**, beating the record (`milestone: "L3"`, `improves_record: true`).

Verbatim output of the isolated official checker (`check_output.txt`):
```json
{"valid": true, "level": "A", "milestone": "L3", "objective": 5, "score": 5, "improves_record": true, "message": "verified nonzero transition"}
```

**Scope note:** This certificate solves the registered machine-checkable subproblem (exact Euclidean Hamiltonian fundamental-loop transition amplitudes at fixed labeled four- and five-valent two-node spin networks). The full open problem in canonical loop quantum gravity—consistent Lorentzian quantization, continuum constraint-algebra closure, physical inner product, and Einstein semiclassical limit—remains open.

---

## Exact Five-Valent Amplitude (`submission/transition.json`)

The operator at active vertex $v$ is
$$\hat{C}_v = \frac{\mathrm{i} N_v}{3 \ell_0^2} \sum_{i,j,k\text{ distinct}} \sigma_{ijk} \operatorname{tr}\!\left\{ L_{ij}^{-1} - L_{ij},\; U_k V U_k^{-1} \right\}, \qquad V = V_\star (Q^2)^{1/4}, \qquad Q = \sum_{p<q<r} \sigma_{pqr} \epsilon_{abc} J_p^a J_q^b J_r^c,$$
where $\sigma_{ijk} = \operatorname{sgn}\det(t_i, t_j, t_k)$ for the five outward tangents
$$t_1=(1,0,0),\quad t_2=(0,1,0),\quad t_3=(0,0,-1),\quad t_4=(-1,-1,1),\quad t_5=(1,2,3).$$
The ten orientation signs are
$$\sigma_{123}=-1,\;\sigma_{124}=+1,\;\sigma_{125}=+1,\;\sigma_{134}=-1,\;\sigma_{135}=+1,\;\sigma_{145}=-1,\;\sigma_{234}=+1,\;\sigma_{235}=-1,\;\sigma_{245}=+1,\;\sigma_{345}=+1.$$

The real coefficient $A_{\text{five}}$ of $\mathrm{i} N_v V_\star / (3\ell_0^2)$ in $\langle \Psi_{\text{final}} | \hat{C}_v | \Psi_{\text{init}} \rangle$ has the exact 7-term spectral expansion $A_{\text{five}} = \sum_{r=1}^{7} c_r \lambda_r^{1/4}$:

| Block origin (ordering, leg $k$, $j_k'$, $\dim$) | Exact eigenvalue $\lambda_r$ of $Q^2$ | Exact spectral coefficient $c_r$ | Quadratic field |
| :--- | :--- | :--- | :--- |
| `before`, $k=5$, $j_5'=\tfrac32$ ($d=4$) | $\dfrac{65 - 10\sqrt{41}}{16}$ | $-\dfrac{3}{5} - \dfrac{13\sqrt{41}}{205}$ | $\mathbb{Q}(\sqrt{41})$ |
| `before`, $k=4$, $j_4'=1$ ($d=4$) | $\dfrac{303 - \sqrt{90609}}{32}$ | $+\dfrac{1}{4} + \dfrac{429\sqrt{90609}}{120812}$ | $\mathbb{Q}(\sqrt{90609})$ |
| `before`, $k=1$, $j_1'=1$ ($d=4$) | $\dfrac{279 - \sqrt{75489}}{32}$ | $-\dfrac{1}{4} - \dfrac{261\sqrt{75489}}{100652}$ | $\mathbb{Q}(\sqrt{75489})$ |
| `after`, $k=5$, $j_5'=\tfrac32$ ($d=3$) | $\dfrac{63}{16}$ | $-\dfrac{2}{9}$ | $\mathbb{Q}$ |
| `before`, $k=5$, $j_5'=\tfrac32$ ($d=4$) | $\dfrac{65 + 10\sqrt{41}}{16}$ | $-\dfrac{3}{5} + \dfrac{13\sqrt{41}}{205}$ | $\mathbb{Q}(\sqrt{41})$ |
| `before`, $k=1$, $j_1'=1$ ($d=4$) | $\dfrac{279 + \sqrt{75489}}{32}$ | $-\dfrac{1}{4} + \dfrac{261\sqrt{75489}}{100652}$ | $\mathbb{Q}(\sqrt{75489})$ |
| `before`, $k=4$, $j_4'=1$ ($d=4$) | $\dfrac{303 + \sqrt{90609}}{32}$ | $+\dfrac{1}{4} - \dfrac{429\sqrt{90609}}{120812}$ | $\mathbb{Q}(\sqrt{90609})$ |

All radicands are squarefree: $41$ is prime, $75489 = 3 \times 25163$, and $90609 = 3 \times 30203$ ($25163$ and $30203$ are prime). Rigorous 128-bit dyadic interval arithmetic certifies
$$A_{\text{five}} \in [-1.825148265736307\ldots,\; -1.825148265736307\ldots] \quad (\text{width } 2.77 \times 10^{-38}),$$
proving strictly $A_{\text{five}} < 0$ (nonzero by more than $1.825$).

---

## First-Principles SU(2) Recoupling Derivation

### 1. Haar Projection and Loop Central Tensor

Using $U^{-1}_{ab} = E_{a,-a} E_{b,-b}\, U_{-b,-a}$ with $E_{f,-f} = (-1)^{1/2-f}$, both terms of $(L_{ij}^{-1} - L_{ij})_{ba} = (U_j G^{-1} U_i^{-1} - U_i G U_j^{-1})_{ba}$ expand in the Condon–Shortley Clebsch–Gordan basis $C_\ell(m,f;M) = \langle j_\ell m, \tfrac12 f \mid j_\ell' M \rangle$, $C_\ell^{\mathrm d}(m,f;M) = E_{f,-f} C_\ell(m,-f;M)$ onto the **identical** exterior attachment tensors $C_i / \sqrt{2j_i'+1}$ and $C_j^{\mathrm d} / \sqrt{2j_j'+1}$, with central vertex tensor
$$M_{ba}(m_i, m_j \to M_i, M_j) = -C_i(m_i, b; M_i)\, C_j^{\mathrm d}(m_j, a; M_j) - C_i^{\mathrm d}(m_i, a; M_i)\, C_j(m_j, b; M_j).$$
Under normalized SU(2) Haar integration over $U_i^{\text{ext}}, U_j^{\text{ext}}, U_i, U_j, G$:
- Spectator segments cancel $(\sqrt{2j_\ell+1})^2$;
- Contracting the attachment intertwiners over $(n_i, n_j, r, s, N_i, N_j)$ produces $(2j_i'+1)(2j_j'+1)$, cancelling the Haar denominators $(2j_i'+1)^{-1}(2j_j'+1)^{-1}$;
- The spin-$\frac12$ arc integral contributes $\sqrt{2}/2 = 1/\sqrt{2}$;
- Summing both ordered orientations $(i,j) \in \{(2,3), (3,2)\}$ doubles the result (since $\sigma_{jik} = -\sigma_{ijk}$ and $L_{ji}^{-1} - L_{ji} = -(L_{ij}^{-1} - L_{ij})$), yielding the exact weight $\sqrt{2}\,\sigma_{23k}$.

### 2. Gauge-Invariant Intertwiner / Wigner $6j$-Symbol Formulation (Method A)

Because $Q$ is an SU(2) scalar, every matrix element can be evaluated strictly in the gauge-invariant intertwiner space $\mathcal{H}_{\text{inv}}(j_1,\dots,j_n; J=\tfrac12)$ with **zero magnetic indices**:

1. **Volume grasping operator via Wigner $6j$-symbols and Brunnemann–Thiemann formula:**
   Using the exact angular-momentum commutator identity
   $$\frac{q_{pqr}}{\mathrm{i}} \equiv \frac{1}{\mathrm{i}}\epsilon_{abc} J_p^a J_q^b J_r^c = \frac{1}{4}\left[(\mathbf{J}_p + \mathbf{J}_q)^2,\; (\mathbf{J}_q + \mathbf{J}_r)^2\right],$$
   we permute each triple $(p,q,r)$ to positions $(1,2,3)$ of the left-associated coupling tree via unitary Racah $6j$ swap matrices $U_{(pqr)}$ and evaluate $q_{123}/\mathrm{i}$ in the $((j_1,j_2)_{K_1}, j_3)_{K_2}$ basis. Every matrix element is cross-checked against the $6j$-free Brunnemann–Thiemann formula (nonzero only for $|a-b|=1$, with $k = \max(a,b)$):
   $$\langle a \mid \frac{q_{123}}{\mathrm{i}} \mid b \rangle = \pm \frac{1}{4} \sqrt{\frac{\bigl((j_1+j_2+1)^2 - k^2\bigr)\bigl(k^2 - (j_1-j_2)^2\bigr)\bigl((K_2+j_3+1)^2 - k^2\bigr)\bigl(k^2 - (K_2-j_3)^2\bigr)}{(2k-1)(2k+1)}},$$
   with $-$ for $a < b$ and $+$ for $a > b$.

2. **Factorization of the loop and auxiliary holonomy contractions:**
   Because $i, j, k$ are distinct legs, summing over the contracted fundamental index ($a$ in the `before` ordering; $b$ in the `after` ordering) factorizes every bra/ket vector in $\mathcal{H}_{\text{inv}}(\vec{j}^{(k\to j_k')}; J=\tfrac12)$ into two exact closed-form recoupling maps:
   - *Single-leg spin-$\frac12$ insertion* ($J=0 \to J=\tfrac12$, $M=-b$, on the last leg of the tree):
     $$C_{\text{last}}^{\mathrm d}(j \to j') = (-1)^{j' - j - \frac12} \sqrt{\frac{2j'+1}{2(2j+1)}}\, E_{b,-b}, \qquad C_{\text{last}}^{T}(j' \to j) = -\frac{1}{\sqrt{2}}\, E_{b,-b}.$$
   - *Two-leg SU(2)-invariant spin-$\frac12$ bridges* (diagonal in the pair spin $S$ at positions $(1,2)$):
     $$B_{\mathrm{I}}(j_1 \leftarrow j_1',\, j_2 \to j_2'; S) = (-1)^{j_1 + j_2' + S}\sqrt{(2j_1'+1)(2j_2'+1)}\begin{Bmatrix} j_1 & j_2' & S \\ j_2 & j_1' & \tfrac12 \end{Bmatrix},$$
     $$B_{\mathrm{II}}(j_1 \to j_1',\, j_2 \to j_2'; S) = (-1)^{j_1 + j_2' + S + \frac12}\sqrt{(2j_1'+1)(2j_2'+1)}\begin{Bmatrix} j_1' & j_2' & S \\ j_2 & j_1 & \tfrac12 \end{Bmatrix}.$$
   Summing over the remaining free index ($\sum_{b=\pm 1/2} E_{b,-b}^2 = 2$) reduces each ordering to $2\sqrt{2}\,\sigma_{23k} \sum_{j_k'} \langle \ell \mid V \mid r \rangle$.

3. **Independent verification (Method B):**
   `solve_and_prove.py` implements an independent magnetic-index tensor contraction built from Racah's factorial Clebsch–Gordan formula and explicit ladder operators $J_z, J_\pm$. Method A and Method B agree **identically** on every single intermediate block $(k, j_k', \text{ordering}, \lambda)$ for both `four` and `five`.

---

## Selection Rules, Symmetry Theorems, and Classification

1. **Dimensionality & minimum-triple vanishing rules:**
   For any real skew-symmetric $d \times d$ matrix $A = Q/\mathrm{i}$, $d \le 1 \implies Q \equiv 0$, and fewer than three nonzero incident spins implies $Q \equiv 0$. On `five`, this immediately eliminates 6 of the 12 intermediate $(k, j_k', \text{ordering})$ blocks: $(k\in\{1,4\}, j_k'=0)$ and $(k=5, j_5'=\frac52)$ in both `before` and `after` all have $d = 1$.

2. **Four-valent calibration & exact $(1 \leftrightarrow 4)$ kernel theorem:**
   For `four` with initial intertwiner $|j_{13}=1, j_{24}=1\rangle$, both methods yield the exact 3-term expansion
   $$A_{\text{four}} = \frac{3}{2}\left(\frac{3}{16}\right)^{1/4} - \frac{3}{2}\left(\frac{1}{2}\right)^{1/4} - \frac{3}{2}\left(\frac{75}{16}\right)^{1/4} \approx -2.481412330453237.$$
   This matches Guedes et al.'s `Out[41]` and `Out[42]` identically:
   $$\frac{\mathrm{i}}{3} A_{\text{four}} = 6^{1/4} \cdot \left(-\frac{\mathrm{i}\bigl(2 - 6^{1/4} + \sqrt{5}\,6^{1/4}\bigr)}{4\sqrt{2}\,3^{1/4}}\right),$$
   where the factor $6^{1/4}$ is precisely the $(1/3!)^{1/4}$ ratio between the ordered and unordered grasp sums absorbed into $V_\star$.
   Moreover, under leg exchange $1 \leftrightarrow 4$, the final singlet $(\frac12, 1, 0, \frac12)$ and $Q^2$ are even ($+1$), while $\sigma_{231} = -1 = -\sigma_{234}$ is odd ($-1$). Hence the transition annihilates the $1 \leftrightarrow 4$-even state $|j_{14}=1, j_{23}=1\rangle$ **identically**, and for any initial intertwiner $|\iota\rangle = \alpha |j_{14}=0\rangle + \beta |j_{14}=1\rangle$ gives $A = \alpha\sqrt{3}\bigl[(3/16)^{1/4} - (1/2)^{1/4} - (75/16)^{1/4}\bigr]$ (giving $A^{(j_{13}=0)} / A^{(j_{13}=1)} = -1/\sqrt{3}$).

3. **Five-valent orientation-parity breaking, destructive cancellation, and Galois sum rules:**
   - The unique initial singlet of $(\frac12, \frac12, \frac12, \frac12, 2)$ carries $J_{1234}=2$ and is totally symmetric ($S_4$-even) on legs $(1,2,3,4)$; the final singlet $(\frac12, 1, 0, \frac12, 2)$ is also $(1 \leftrightarrow 4)$-even.
   - In `after`, leg 3 carries spin $0$, so the orientation-breaking triple $(2,3,5)$ drops out. Exact $(1 \leftrightarrow 4)$ parity is restored: $k=1$ and $k=4$ share the identical eigenvalue $\lambda = \frac{35}{4}$ with equal-and-opposite coefficients $+\frac{4}{7}$ and $-\frac{4}{7}$, causing **exact destructive cancellation**.
   - In `before`, leg 3 is active ($j_3 = \frac12$), so $\sigma_{235} = -1$ breaks $(1 \leftrightarrow 4)$ orientation parity and splits $k=1$ ($\lambda_\pm^{(1)} \in \mathbb{Q}(\sqrt{75489})$) from $k=4$ ($\lambda_\pm^{(4)} \in \mathbb{Q}(\sqrt{90609})$).
   - Each $d=4$ block produces a Galois-conjugate pair $(\lambda_\pm, c_\pm)$ whose rational sum $c_+ + c_-$ equals the exact volume-free ($V \to I$) overlap: $-\frac12$ ($k=1$), $+\frac12$ ($k=4$), and $-\frac65$ ($k=5$). Notably, $(c_+ + c_-)_{k=1} + (c_+ + c_-)_{k=4} = 0$, proving that the survival of the $k\in\{1,4\}$ sector is a pure quantum-volume / orientation-asymmetry effect.

4. **Classification of all arc outcomes $(j_2', j_3') \in \{0,1\}^2$ at the five-valent vertex:**
   - $(0, 0)$: **Forbidden** (no SU(2) singlet intertwiner, since $\max J_{1234} = 1 < 2$).
   - $(1, 0)$ (target fixture): Unique singlet, 7 exact quadratic-field terms, $A \approx -1.825148265736$.
   - $(0, 1)$: Unique singlet, 7 exact quadratic-field terms, $A \approx -0.472165229776$ (distinct from $(1,0)$ due to $t_5$ breaking $2 \leftrightarrow 3$ symmetry).
   - $(1, 1)$: 3-dimensional final singlet space; intermediate `after` $J=\frac12$ blocks reach $d = 7$ ($k=5, j_5'=\frac32$) and $d = 8$ ($k\in\{1,4\}, j_k'=1$), crossing beyond the $d \le 4$ quadratic-radical regime into cubic/quartic algebraic volume spectra.

5. **Self-adjointness / reversibility:**
   Since $(L_{ij}^{-1} - L_{ij})^\dagger = -(L_{ij}^{-1} - L_{ij})$ and $(U_k V U_k^{-1})^\dagger = U_k V U_k^{-1}$, the symmetrized operator $\hat{C}_v$ is Hermitian: $\langle \Psi_{\text{init}} | \hat{C}_v | \Psi_{\text{final}} \rangle = \overline{\langle \Psi_{\text{final}} | \hat{C}_v | \Psi_{\text{init}} \rangle}$.

---

## Sources Verified

All sources listed below were opened and verified directly during this work:

1. T. L. M. Guedes, G. A. Mena Marugán, M. Müller, and F. Vidotto, *Taming Thiemann's Hamiltonian constraint in canonical loop quantum gravity: reversibility, eigenstates and graph-change analysis*, Phys. Rev. D (2025), DOI: `10.1103/hjdk-kdhk`, <https://arxiv.org/abs/2412.20272> (full HTML text verified: derives 3-valent and 4-valent actions in Secs. VI–VII and volume action in Sec. VIII; contains no 5-valent calculations).
2. T. L. M. Guedes et al., supplemental Mathematica notebook `GC_canonicalLQG.nb`, <https://github.com/ThiagoLMGuedes/Canonical_LQG> (inspected `Out[41]` and `Out[42]`: verified exact calibration match up to $6^{1/4}$).
3. T. Thiemann, *Quantum Spin Dynamics (QSD)*, Class. Quantum Grav. **15**, 839 (1998), DOI: `10.1088/0264-9381/15/4/011`, <https://arxiv.org/abs/gr-qc/9606089>.
4. J. Brunnemann and T. Thiemann, *Simplification of the Spectral Analysis of the Volume Operator in Loop Quantum Gravity*, Class. Quantum Grav. **23**, 1289 (2006), DOI: `10.1088/0264-9381/23/4/014`, <https://arxiv.org/abs/gr-qc/0405060>.
5. K. Giesel and T. Thiemann, *Algebraic Quantum Gravity (AQG) II. Semiclassical Analysis*, Class. Quantum Grav. **24**, 2499 (2007), DOI: `10.1088/0264-9381/24/10/004`, <https://arxiv.org/abs/gr-qc/0607100>.
6. E. F. Borja, J. Díaz-Polo, I. Garay, and E. R. Livine, *U(N) invariant dynamics for a simplified Loop Quantum Gravity model*, J. Phys.: Conf. Ser. **314**, 012041 (2011), DOI: `10.1088/1742-6596/314/1/012041`, <https://arxiv.org/abs/1012.3832>.
7. H. Sahlmann and W. Sherif, *Finding and characterising physical states of Euclidean Abelianized loop quantum gravity using neural quantum states* (2026), <https://arxiv.org/abs/2604.14067>.

---

## Reproduction

```bash
# 1. Run exact first-principles derivation, cross-checks, classification, and regenerate submission/transition.json
python3 solve_and_prove.py

# 2. Verify submission against a fresh isolated copy of the official checker
python3 -I check.py submission
```
