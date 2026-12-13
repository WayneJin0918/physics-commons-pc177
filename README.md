# PC-177 Certified Solution: Zero-Pressure Strange-Matter Stability at the Exact Window-Closure Limit

## Summary

We construct a rigorously interval-certified witness for Physics Commons problem **PC-177** (*Certified zero-pressure stability near window closure in the flavor-dependent QMDD equation of state* at $T = 0$, $\kappa = 0$) that pushes the strange-to-light coupling ratio $\alpha = C_s / C_{ud}$ to the **exact 12-decimal-place mathematical ceiling** of the model's strange-matter stability window:

| Quantity | Value |
| --- | --- |
| Published feasible record (Teruya, Lugones & Grunfeld, arXiv:2611.23071v1) | $\alpha = 1.135$ (closure estimate $\alpha_{\mathrm{crit}} \simeq 1.136$) |
| Exact analytical window-closure ceiling $\alpha_{\max}$ | `1.1359724696707812548287149351985641728556673006438...` |
| **Certified witness $\alpha$ (`witness_alpha`)** | **`1.135972469670`** ($\alpha_{\max} - \alpha = 7.8125 \times 10^{-13}$) |
| **Official checker score (`floor(alpha, 1e-4)`)** | **`1.1359`** (exact mathematical maximum possible under 4-decimal floor scoring; $\alpha_{\max} < 1.1360$) |
| Certified parameters $(a, C_{ud}, \alpha)$ | `(5.538202835795, 42.702253677576, 1.135972469670)` |
| Official checker verdict | `valid=true`, `level="A"`, `milestone="L3"`, `improves_record=true` |

In addition to certifying all benchmark requirements ($e^0_{uds} < 930\ \mathrm{MeV}$, $e^0_{uds} < e^0_{ud}$, and $0 < c_{s,uds}^2/c^2 < 1$), the witness simultaneously certifies the stricter classical Bodmer–Witten nuclear-stability inequality $e^0_{uds} < 930\ \mathrm{MeV} < e^0_{ud}$ (so two-flavor $ud$ quark matter is unstable relative to $^{56}\mathrm{Fe}$ while three-flavor $uds$ quark matter is absolutely stable).

---

## Thermodynamic Equilibrium Equations

In the fixed $T=0$, $\kappa=0$ flavor-dependent QMDD model ($\hbar c = 197.3269804\ \mathrm{MeV\,fm}$, $m_u = m_d = 3.45\ \mathrm{MeV}$, $m_s = 93\ \mathrm{MeV}$, $m_e = 0.51099895\ \mathrm{MeV}$, $q_u = +2/3$, $q_d = q_s = -1/3$, $r = a/3$), each active quark flavor $i$ with density $n_i > 0$ has Fermi momentum $k_i = \hbar c (\pi^2 n_i)^{1/3}$, effective mass $M_i(n_i) = m_i + C_i n_i^{-r}$ ($C_u = C_d = C_{ud}$, $C_s = \alpha C_{ud}$), and energy density $\epsilon_i(n_i) = \mathcal{E}_6(k_i, M_i)$.

Thermodynamic consistency gives the total chemical potential and single-flavor stiffness:

$$
\mu_i = \frac{d\epsilon_i}{dn_i} = E_{F,i} + M_i'(n_i)\,n_{s,i},
\qquad
H_i = \frac{d\mu_i}{dn_i} = \frac{k_i^2}{3 n_i E_{F,i}} + \frac{2 M_i M_i'}{E_{F,i}} + M_i'' n_{s,i} + (M_i')^2 \frac{\partial n_{s,i}}{\partial M_i},
$$

where $E_{F,i} = \sqrt{k_i^2 + M_i^2}$ and $n_{s,i} = \partial \mathcal{E}_6 / \partial M_i$ is the scalar density. Across the entire benchmark domain $(a, C_{ud}, \alpha) \in [5,6]\times[35,55]\times[1,1.5]$ and $n_i \in [0.001, 4]\ \mathrm{fm}^{-3}$, we verify $H_i(n_i) > 55\ \mathrm{MeV\,fm}^3 > 0$, proving strict convexity of $\epsilon_i(n_i)$ and hence **uniqueness** of the positive-density charge-neutral zero-pressure equilibrium root in each phase.

At $P = 0$ and $Q = 0$ under weak equilibrium $\mu_i = \mu_B/3 - q_i \mu_e$, the energy per baryon satisfies $e^0 = \epsilon/n_B = \mu_B$, and the equilibrium sound speed squared is

$$
\frac{c_s^2}{c^2} = \frac{n_B}{\mu_B S},
\qquad
S = \frac{1}{9}\sum_i H_i^{-1} - \frac{\left(\frac{1}{3}\sum_i q_i H_i^{-1}\right)^2}{\chi_e + \sum_i q_i^2 H_i^{-1}}.
$$

### Physical Properties of the Certified Witness

At $(a, C_{ud}, \alpha) = (5.538202835795, 42.702253677576, 1.135972469670)$:

- **$uds$ phase ($n_B = 0.647620395063\ \mathrm{fm}^{-3}$):**
  - $n_u = 0.647617027\ \mathrm{fm}^{-3}$, $M_u = 98.68\ \mathrm{MeV}$, $k_{F,u} = 366.21\ \mathrm{MeV}$, $M_u' n_{s,u} = -63.16\ \mathrm{MeV}$, $\mu_u = 316.11\ \mathrm{MeV}$, $H_u = 462.05\ \mathrm{MeV\,fm}^3$
  - $n_d = 0.628588437\ \mathrm{fm}^{-3}$, $M_d = 104.07\ \mathrm{MeV}$, $k_{F,d} = 362.58\ \mathrm{MeV}$, $M_d' n_{s,d} = -70.28\ \mathrm{MeV}$, $\mu_d = 306.95\ \mathrm{MeV}$, $H_d = 502.10\ \mathrm{MeV\,fm}^3$
  - $n_s = 0.666655721\ \mathrm{fm}^{-3}$, $M_s = 195.54\ \mathrm{MeV}$, $k_{F,s} = 369.76\ \mathrm{MeV}$, $M_s' n_{s,s} = -111.34\ \mathrm{MeV}$, $\mu_s = 306.95\ \mathrm{MeV}$, $H_s = 472.76\ \mathrm{MeV\,fm}^3$
  - Because the larger effective mass and $\alpha$-enhanced coupling amplify the attractive rearrangement term $M_s' n_{s,s} = -111.34\ \mathrm{MeV}$, equilibrium occurs at $n_s > n_d$, producing a slight negative quark charge neutralized by a **positron Fermi sea** ($\mu_e = -9.16498\ \mathrm{MeV}$, $n_e = -3.368 \times 10^{-6}\ \mathrm{fm}^{-3}$).
- **$ud$ phase ($n_B = 0.429370654119\ \mathrm{fm}^{-3}$):**
  - $n_u = 0.463689571\ \mathrm{fm}^{-3}$, $n_d = 0.824422391\ \mathrm{fm}^{-3}$, neutralized by an electron Fermi sea ($\mu_e = +198.38375\ \mathrm{MeV}$, $n_e = 0.034319\ \mathrm{fm}^{-3}$), with $c_{s,ud}^2/c^2 = 0.95688$.
- **55-digit interval-certified strict margins (Krawczyk contraction over checker radii):**
  - $930 - e^0_{uds,\mathrm{upper}} = 7.153 \times 10^{-12}\ \mathrm{MeV}$ (enclosure width $1.545 \times 10^{-19}\ \mathrm{MeV}$; margin/width $= 4.63 \times 10^7$)
  - $e^0_{ud,\mathrm{lower}} - 930 = 2.135 \times 10^{-11}\ \mathrm{MeV}$ (enclosure width $4.194 \times 10^{-19}\ \mathrm{MeV}$; margin/width $= 5.09 \times 10^7$)
  - $1 - (c_{s,uds}^2/c^2)_{\mathrm{upper}} = 2.216 \times 10^{-13}$ (enclosure width $3.939 \times 10^{-21}$; margin/width $= 5.63 \times 10^7$; note that the checker compares unrounded 55-digit intervals and only rounds outward to 12 digits for display).

---

## Exact Window-Closure Analysis

The strange-matter window in the $(a, C_{ud})$ plane closes at the **codimension-3 vertex** where all three stability boundaries intersect simultaneously:
1. $e^0_{uds}(a, C_{ud}, \alpha) = 930\ \mathrm{MeV}$ (nuclear-stability ceiling from above in $C_{ud}$),
2. $e^0_{uds}(a, C_{ud}, \alpha) = e^0_{ud}(a, C_{ud})$ (two-vs-three-flavor preference boundary from the left in $a$, driven rapidly rightward as $\alpha$ increases),
3. $c_{s,uds}^2(a, C_{ud}, \alpha)/c^2 = 1$ (nearly vertical surface-causality wall from the right in $a$, nearly frozen near $a \approx 5.538$).

Solving these three equations simultaneously to 80-digit precision yields the exact closure point:

$$
\begin{aligned}
a^* &= 5.5382028357965161720216254384032319129102707198932\dots \\
C_{ud}^* &= 42.702253677555345650348380862749040844201454185997\dots\ \mathrm{MeV\,fm}^{-a^*} \\
\alpha_{\max} &= 1.1359724696707812548287149351985641728556673006438\dots
\end{aligned}
$$

### Which Constraint Closes the Window?

**All three constraints bind simultaneously** at $(a^*, C_{ud}^*, \alpha_{\max})$:
- Letting $g = (e^0_{uds} - 930,\; e^0_{uds} - e^0_{ud},\; c_{s,uds}^2/c^2 - 1) < 0$, the exact inverse sensitivity row at $(a^*, C_{ud}^*, \alpha_{\max})$ is
  $$
  \frac{\partial \alpha}{\partial g} = \bigl(+9.387288 \times 10^{-4}\ \mathrm{MeV}^{-1},\;\; +1.838107 \times 10^{-2}\ \mathrm{MeV}^{-1},\;\; +1.131104\bigr).
  $$
  Because all three Lagrange multipliers are **strictly positive**, any strict interior point ($g_1, g_2, g_3 < 0$) near the vertex satisfies $\alpha < \alpha_{\max}$.
- **Global optimality across $C_{ud} \in [35, 55]$:** Tracing the ridge $\{e^0_{uds} = e^0_{ud},\; c_{s,uds}^2/c^2 = 1\}$ over the entire benchmark domain $C_{ud} \in [35, 55]$ shows that both $\alpha$ and $e^0$ increase strictly monotonically with $C_{ud}$: from $(C_{ud}=35,\; \alpha=1.10992,\; e^0=903.00\ \mathrm{MeV})$ up to $(C_{ud}^* = 42.70225,\; \alpha_{\max}=1.13597246967,\; e^0=930.00\ \mathrm{MeV})$, and beyond $C_{ud}^*$ every ridge point violates $e^0_{uds} < 930\ \mathrm{MeV}$ (reaching $e^0 = 965.82\ \mathrm{MeV}$ at $C_{ud} = 55$).
- **Classical Bodmer–Witten sub-window:** Along the triple point $(a_{\mathrm{tp}}(\alpha), C_{\mathrm{tp}}(\alpha))$, the curve $e^0_{ud} = 930\ \mathrm{MeV}$ has steeper negative slope ($dC_{ud}/da = -9.378$) than $e^0_{uds} = 930\ \mathrm{MeV}$ ($dC_{ud}/da = -6.110$). Consequently, the stricter classical Bodmer–Witten triangle $\{e^0_{uds} < 930 < e^0_{ud},\; c_{s,uds}^2 < 1\}$ remains non-empty for every $\alpha < \alpha_{\max}$ and pinches off at the **exact same ceiling** $\alpha_{\max}$.
- **Exact match to published Table 1 (arXiv:2611.23071v1):** Our solver reproduces every tabulated entry of Teruya, Lugones & Grunfeld (e.g., $\alpha=1.000 \to a_{\mathrm{tp}}=4.751, C_{\mathrm{tp}}=50.9, a_c=5.477$; $\alpha=1.135 \to a_{\mathrm{tp}}=5.533, C_{\mathrm{tp}}=42.8, a_c=5.538$; $\alpha=1.140 \to a_{\mathrm{tp}}=5.560, C_{\mathrm{tp}}=42.5, a_c=5.540$) and confirms that at $\alpha = 1.135972469671$, $a_c - a_{\mathrm{tp}} = -1.075 \times 10^{-12} < 0$ (window already closed). Thus `1.135972469670` is the largest feasible 12-decimal-place value of $\alpha$, and `1.1359` is the sharpest possible 4-decimal benchmark score.

---

## Literature Verification & Novelty

All sources below were opened directly and verified before citing; an arXiv API check for QMDD and Teruya/Lugones papers confirms that arXiv:2611.23071v1 (submitted 17 Nov 2026) is the latest published result on this model and only reports a direct feasible scan endpoint at $\alpha = 1.135$ with an approximate 3-decimal closure estimate $\alpha_{\mathrm{crit}} \simeq 1.136$. Our certified witness at $\alpha = 1.135972469670$ (score `1.1359`) strictly improves the published feasible record and establishes the exact 50-digit closure ceiling $\alpha_{\max} = 1.13597246967078\dots < 1.1360$.

1. **G. Teruya, G. Lugones, and A. G. Grunfeld**, *Flavor-dependent quark-mass scaling and the fate of the strange-matter window in self-bound quark stars*, arXiv:2611.23071v1 (17 Nov 2026). Opened: <https://arxiv.org/abs/2611.23071> and <https://arxiv.org/html/2611.23071v1>.
2. **G. Teruya, G. Lugones, and A. G. Grunfeld**, *Self-bound quark stars with a first-order two-to-three flavor phase transition*, arXiv:2511.16874v2 (last revised 16 Mar 2026). Opened: <https://arxiv.org/abs/2511.16874>.
3. **E. Farhi and R. L. Jaffe**, *Strange matter*, Phys. Rev. D **30**, 2379 (1984). Verified via Crossref metadata API: <https://doi.org/10.1103/physrevd.30.2379>.
4. **Y. Bai and T.-K. Chen**, *QCD Vacuum Energy and Its Implication for Quark Nugget Stability*, Phys. Rev. D (2026), arXiv:2502.20241. Opened: <https://arxiv.org/abs/2502.20241>.
5. **Y. Bai and T.-K. Chen**, *Approaching Stable Quark Matter*, Eur. Phys. J. C (2026), arXiv:2410.19678. Opened: <https://arxiv.org/abs/2410.19678>.

---

## Reproduction Commands

Generate `submission/witness.json` and run the full closure analysis + independent 55-digit interval certification:

```bash
python3 solve_and_certify.py
```

Verify `submission/witness.json` with an isolated copy of the official PC-177 checker (`check.py` + `records.json`):

```bash
python3 -I check.py /path/to/submission
```

The verbatim official checker JSON output is stored in `check_output.txt`.
