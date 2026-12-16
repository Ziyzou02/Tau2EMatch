# I13 polynomial coefficients

[I13_polynomials.json](I13_polynomials.json) supplies exact rational coefficient tables for the native I13 integrand and its ordinary-soft subtraction. I13 is the finite internal-photon 1+3 integral in the manuscript's matching formula. The JSON is a supplementary export for inspection and independent use; production scripts calculate the polynomial expressions directly and do not load this file.

## Table format

For `polynomials13`, the ordered variables are `(a,b,x,y,zeta)`, and `g7`, `g8`, `g9` denote G7, G8, G9. An entry with powers `(p0,p1,p2,p3,p4)` and coefficient `c` contributes `c*a^p0*b^p1*x^p2*y^p3*zeta^p4`. Summing all entries gives the polynomial. The momentum degrees in `(x,y,zeta)` are respectively 7, 8 and 9.

For `soft_polynomials13`, the ordered variables are `(a,c)`, and `h0` through `h3` denote H0 through H3 in the ordinary-soft subtraction. Coefficients are exact integer or rational strings.

## Source correspondence

The mathematical producers are [finite13_tau_parametric.wl](../script/four_loop_sp_edm/finite13_tau_parametric.wl), [finite13_native_soft_check.wl](../script/four_loop_sp_edm/finite13_native_soft_check.wl), [finite13_codegen.wl](../script/four_loop_sp_edm/finite13_codegen.wl) and [finite13_derive.wl](../script/four_loop_sp_edm/finite13_derive.wl). A generator for this exact JSON serialization is not included.

The JSON's `provenance` fields record expression-level correspondence with the polynomial helpers from which the tables originate. `exact_rational_values_checked` records 21 transcription comparisons. These metadata describe the table's provenance and limited validation scope; they are not an executable check of the physical traces, four-loop matching or numerical quadratures.
