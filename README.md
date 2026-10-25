# Tau2EMatch

Source code for reproducing the results of *Four-loop electron EDM matching and timelike tau electric dipole form factor* ([arXiv:2610.28400](https://arxiv.org/abs/2610.28400)).

Install the [required dependencies](docs/DEPENDENCIES.md), including the separately obtained [LiteRed2 sources](script/three_loop_tau_edm/vendor/README.md). Run from the project root:

```text
python -B script/reproduce.py --plan
python -B script/reproduce.py --run all
```

See the [calculation guide](script/README.md), [independent checks](crosscheck/README.md), and [figure instructions](script/tau_pair_phenomenology/README.md) for details.

[group_review/](group_review/README.md) provides a convenient way to review and check the results by organizing related calculations and results into different classes.
