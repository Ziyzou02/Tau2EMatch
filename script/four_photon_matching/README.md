# CP-odd four-photon matching

Compute the leading local four-photon interaction induced by a tau dipole and a scalar-pseudoscalar four-tau operator. The calculation uses exact arithmetic in the Wolfram kernel and requires no additional packages.

## Conventions and method

Use metric `(+---)`, `D=4-2 eps`, `tr(1)=4`, `epsilon^{0123}=+1`, `eOS>0` and `Q_tau=-1`. The mass `M` and charge `eOS` are on-shell inputs; `dR` and `CSP` are MSbar coefficients. The source interactions are

\[
\mathcal L_{\rm CP}
=-\frac{i}{2}d_R\bar\tau\sigma^{\mu\nu}\gamma_5\tau F_{\mu\nu}
+C_{SP}(\bar\tau\tau)(\bar\tau i\gamma_5\tau),
\]

with no factor `1/2` in the four-fermion term. The matched operator is

\[
\mathcal L_{\gamma^4}^{\rm CP}
=C_{\gamma^4}(F_{\mu\nu}F^{\mu\nu})
(F_{\rho\sigma}\widetilde F^{\rho\sigma}).
\]

A constant physical field with all six independent components projects the derivative-free coefficient. With `U=sigma.F/2`, the coincident propagator is expanded through fourth order in the field:

\[
S_F(x,x)=\frac{M e^{\gamma_E\epsilon}\mu^{2\epsilon}}{16\pi^2}
\int_0^\infty dt\,t^{-2+\epsilon}e^{-M^2t}
\det{}^{1/2}\!\left[\frac{e t F^\mu{}_{\nu}}{\sin(e t F^\mu{}_{\nu})}\right]
e^{e t U}.
\]

The scalar-kernel derivative vanishes at coincidence, leaving numerator `M`. Physical spin matrices implement the barred Clifford algebra; the hatted Gaussian measure remains in `t^(-D/2)`, giving the BMHV continuation. The symbol `Lmu` denotes `log(mu^2/M^2)`, with canonical MSbar operator scale factors stripped off. This is the analytic weak-field expansion at leading order in external photon momenta. Background-field conventions are discussed in [Ahmadiniaz et al., arXiv:2003.02508](https://arxiv.org/abs/2003.02508).

Writing `S_F=sum_n S_n`, the contact contribution follows from

\[
C_{SP}\{\operatorname{tr}S_F\operatorname{tr}(i\gamma_5S_F)
-\operatorname{tr}(S_F i\gamma_5S_F)\}.
\]

The `1+3` term includes both orientations; `2+2` occurs once. Differentiation in four labelled fields supplies photon assignments and orderings. The `0+4` contribution is also evaluated. The source counterterm is obtained from the pole of the one-photon insertion. Regulated contributions are combined before taking the finite Laurent coefficient.

## Files and execution

| File | Purpose |
|---|---|
| [setup.wl](setup.wl) | Conventions, matrices, invariant projection and I/O |
| [constant_field.wl](constant_field.wl) | Regulated coincident propagator through fourth order |
| [dipole.wl](dipole.wl) | Local dipole (a), source mixing and counterterm (b) |
| [contact.wl](contact.wl) | Direct/exchange `1+3` (c), `2+2` (d) and `0+4` contributions |
| [assemble.wl](assemble.wl) | Laurent expansion and renormalized coefficient |
| [run_all.wl](run_all.wl) | Batch and notebook entry |
| [run_all.ps1](run_all.ps1) | Windows PowerShell entry |

Run from the repository root, with the console kernel on `PATH`:

```text
math -noinit -noprompt -script script/four_photon_matching/run_all.wl
```

On Windows:

```powershell
./script/four_photon_matching/run_all.ps1
```

The PowerShell entry accepts `-Kernel` or the `BMHV_WOLFRAM` environment variable to select the console executable. Batch entries use a fresh kernel for each stage, in order `constant_field -> dipole -> contact -> assemble`. Individual stages use the same command-line flags.

In Mathematica, open the saved `run_all.wl` in its source directory and select **Run Package**, or load the file with `Get`. Notebook execution uses the current kernel; start with unassigned input symbols `M`, `eOS`, `CSP`, `dR`, `eps`, `Lmu` and `f01` through `f23`.

## Outputs

Results are written to `numer_out/four_photon_matching/` under the calculation root.

| File | Contents |
|---|---|
| `constant_field_results.wl` | Field invariants, heat-kernel coefficients and regulated propagator |
| `dipole_results.wl` | Dipole kernel, one-photon source, counterterm and panels (a), (b) |
| `contact_results.wl` | Direct/exchange contributions and panels (c), (d) |
| `matching_results.wl` | Panel Laurent expansions and the finite coefficient `Cgamma4` |
| `matching.tsv` | Plain-text expressions for each panel, the counterterm and their sum |

The final coefficient is also printed to the console. The calculation retains `O(e^3 dR)` and `O(e^4 CSP)`; derivative operators, higher QED orders and electron-nucleus matrix elements are outside its scope.
