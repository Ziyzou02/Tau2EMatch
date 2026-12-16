# Timelike form factor and collider inputs

[phenomenology.py](phenomenology.py) provides the timelike response, Belle
and projected uncertainties, and the cancellation ratio. It checks the
analytic form factor against its parameter integral below, at and above
the pair threshold. Run from the repository root with NumPy and mpmath.

```text
python -B script/tau_pair_phenomenology/phenomenology.py
```

[Figure 3](../molecular_edm/README.md) uses these inputs together with the
two molecular measurements and their nucleus-dependent responses.
Generate it with `python -B script/molecular_edm/tau_sources.py`.
