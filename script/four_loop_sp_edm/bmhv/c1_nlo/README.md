# Auxiliary bare-coordinate c1 NLO coefficient

This directory solves the E1 three-loop finite electron-dipole condition using the E2 and leading c1/c3 results. For `c1=u1 a0+u2 a0^2+...`, it calculates

\[
u_2=\frac{66960\zeta(3)+3836}{8835}
\]

in the auxiliary bare-coordinate prescription defined by [evanescent_scheme.wl](../../../common/evanescent_scheme.wl). This `c1` belongs to `T=1+epsilon C`; it is not the manuscript's renormalized finite-subtraction coefficient `b_1`. The generated finite E1 projection is an ingredient shared with the finite-subtraction calculation, but equality of an ingredient does not establish equality of the complete source prescriptions.

## Calculation files

| File | Function |
|---|---|
| [run.py](run.py) | Runs generation, reduction and evaluation, with worker and checkpoint controls. |
| [producer.py](producer.py) | Calls the diagram and forest engines in [crosscheck/c1_g0_4/src](../../../../crosscheck/c1_g0_4/src) in separate processes. |
| [reduce.wl](reduce.wl) | Constructs F3 and equal-mass V3 bases with [reduction.wl](../../../three_loop_tau_edm/reduction.wl). |
| [evaluate.wl](evaluate.wl) | Evaluates the finite E1 term and two-loop residues, and solves the coefficient condition. |

The generated sectors comprise eighteen bare electron-current diagrams, one-loop E1 mixing and two-loop feedback, E1 self-mixing A/B, 74 four-fermion diagrams including open penguins, dipole X/W, and the finite electron-hatted-dipole/EOM contribution K. The four-fermion projection is B31; intermediate mixing sectors and local forests are included.

## Run

From the Tau2EMatch root:

```text
python -B script/run_coefficients.py --stage c1-nlo --workers 2
```

The project entry supplies the E2 and leading-coefficient prerequisites. The local `run.py` supports `--stage generate|reduce|evaluate|all`, `--workers`, `--resume` and `--plan`. Generation without `--resume` requires an empty results directory. `--resume` uses complete graph checkpoints, aggregates them in source-index order, and executes reduction and evaluation.

## Inputs and coefficient condition

The prerequisites are `three_loop_tau_edm/e2_result.wl` and the leading-coefficient files `one_loop_inputs.wl` and `c1_leading.wl` under the selected output root.

The evaluator solves

\[
u_2=-\frac{r_1+u_1(2z_{e,21}+p_{21}+K-h_{21})-v_1k_{11}-b_1v_2}
{4z_{e,1}+p_1-z_{11}}.
\]

Here `b1=1/6` denotes the internal one-loop mixing coefficient (the generated `w1` input), not the manuscript's finite `b_1`.

The generated inputs are `r1=23/9+48 zeta(3)`, `K=8/3`, `h21=1379/27`, `k11=19/54` and `p21=217/12`. The analytic massless-QED renormalization inputs are `Z2 Z3^(1/2)=1+a zf1+a^2[1/(2 epsilon^2)+3/(4 epsilon)]+...` and `z_e,21=3`, for `Nf=3` in Feynman gauge.

For r1, the electron-current term of the Maxwell-EOM source is evaluated explicitly. The treatment of closed muon/tau-current blobs uses charge conjugation, the CP-odd two-photon tensor at zero insertion momentum and vertex counting. The calculation uses complete charge-conjugate diagram and counterterm sets for the leading-static physical projection.

## Outputs and dependencies

The default output directory is `numer_out/four_loop_sp_edm/c1_nlo/`. `BMHV_OUTPUT_ROOT` selects the output root; `BMHV_PYTHON` and `BMHV_WOLFRAM` select the interpreters.

`results/r1.wl`, `results/two_loop_evaluated.wl` and `results/assembly.wl` contain the evaluated expressions and checks. The calculation checks input availability, master-integral resolution, UV and kinematic consistency, and the solved zero condition.

The workflow uses Python, a Wolfram kernel and the external LiteRed2/RNL reduction sources installed according to [the setup instructions](../../../three_loop_tau_edm/vendor/README.md). Python packages are listed in [requirements.txt](../../../requirements.txt). The [reproduction instructions](../../../../README.md) describe environment configuration.

## Forests and projection implementation

The two-loop mixing contains every local subgraph counterterm \(-K_\gamma\) multiplied by its D-dimensional cograph. Positive epsilon powers in that cograph contribute when multiplied by counterterm poles. The internal mixing sum precedes the final projection. \(k_{11}\) is extracted from the B31 single pole of the complete forest; \(K\) comes from the physical dipole's generated electron-hat and EOM directions. They are distinct contributions.

For E1 self-mixing A/B classes, [producer.py](producer.py) uses an outer Taylor expansion with one power of each external momentum. The projector \(\operatorname{tr}[\not p'X^\mu\not p\hat\gamma_\mu\gamma^5]\) already contains one \(p\) and one \(p'\), with \(p^2=p'^2=0\). A pure quadratic \(p\) term is proportional to \(p^2(p\cdot p')\) after projection and vanishes; the corresponding \(p'\) term also vanishes. The mixed term gives the required \((p\cdot p')^2\). This restriction applies to the outer expansion of bare diagrams and reduced cographs. The local subgraph Taylor degrees and complete forests remain part of the calculation.

The two-loop four-fermion calculation contains all 74 standard and open-penguin diagrams. The c1 equation needs the final B31 pairing, but the internal T2 mixing basis and subgraph counterterms are not restricted to B31.

The [exact-trace helpers](../../../common/dirac_optimizations.py) use the vanishing of ordinary odd-gamma traces and cache ordinary traces by both the complete index sequence and the set of barred indices. The cache returns independent copies, and each diagram process fixes its index convention. These algebraic reductions preserve the integral families, epsilon depths and counterterm content.

The one-loop coefficient `u1` enters the two-loop E1 zero condition, while `u2` enters the three-loop condition. The two-loop mixing entry whose single pole is `k11` has double pole `10/9`, consistent with the one-loop RG relation. The NLO equation uses `v2=0` from the [scheme definition](../../../common/evanescent_scheme.wl); changing that input changes the solved coefficient.

Production and check entries share diagram and forest engines. The distinct gauge, FeynCalc and reduction-method comparisons have the scopes in [coverage.md](../../../../crosscheck/coverage.md). The coefficient equation alone does not establish a complete finite four-loop transformation between source prescriptions.
