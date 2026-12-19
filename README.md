# Bounds at both endpoints of the Riesz Lieb–Oxford inequality

[Full proof with references](RESULT.md) for [Physics Commons PC-9149](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9149), using ordered pairs. Integer count variance, a corrected potential on a tree of bisected boxes and an average over scales yield a uniform bound linear in the small exponent above the limiting constant 1. The derivative at zero gives a logarithmic inequality. A separate ball estimate controls the opposite endpoint up to bounded additive error. The optimal constant in the interior remains open.

Run `sh verify.sh` with Python 3 and no extra packages. [Recorded output](check_output.txt) includes rational arithmetic checks on constants, counts and telescoping, and decimal tests of the transfer inequality. Tiny signed differences around zero reflect finite precision. The proof does not rely on the sampled tests.

Text and data under CC BY 4.0. Code under Apache-2.0.
