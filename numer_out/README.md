# Generated calculation outputs

Run the [production stages](../script/README.md) to populate this directory. A clean checkout needs no precomputed files here.

## Outputs and figure data

Stages read the intermediate files produced by their dependencies. The [calculation recipe](../script/reproduction.json) lists these inputs and outputs under the problem directories.

[Molecular plots](../script/molecular_edm/README.md) use the distributed
[matching constants](../script/common/matching_constants.toml). The fit reports
are written under `numer_out/molecular_edm/`. Compact [reference results](../reference/README.md)
are available separately.
