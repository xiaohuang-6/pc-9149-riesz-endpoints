# Work log, 19 December 2026 UTC

- Started from stratified couplings. One particle per cell removes cross terms but yields only a lower bound. The general ball estimate at small exponent has a logarithmic loss.
- Kept the fractional part in the integer variance inequality. Derived the bisection potential with separate contributions from the two nearest integers, checked the signs for both remainder cases, and averaged the weighted tree over scale and orientation. Rechecked the ordered-pair coefficient at both endpoints. Used independent radial smoothing before differentiating for the logarithmic kernel.
- Ran sh verify.sh. Exact inequalities for 935 occupancy cases, rational margins and a separate telescoping computation passed. The 64-digit decimal diagnostic tested 33,711 splits for each of five exponents with tolerance 1e-58. The worst negative residual was about 2e-64 in magnitude. See the verification excerpt in trace/events.jsonl.
