# Exact Weyl–Heisenberg SICs in eleven dimensions between 77 and 100

Archived on Zenodo: [doi:10.5281/zenodo.25577956](https://doi.org/10.5281/zenodo.25577956). This DOI
always leads to the latest version; version 1.0.0 is
[doi:10.5281/zenodo.25577957](https://doi.org/10.5281/zenodo.25577957).

A SIC in dimension `d` is a set of `d²` equiangular lines in `ℂ^d`, the largest number possible. This
repository contains exact Weyl–Heisenberg SICs in dimensions

> 77, 81, 82, 85, 87, 88, 90, 92, 94, 96 and 100,

and a program that proves that they are SICs. Each solution is a file of integers. They describe a
number field and, in it, the overlaps of a unit vector `ψ`. The `d²` images of `ψ` under the
Weyl–Heisenberg group have squared overlap exactly `1/(d+1)`.

The paper [*Exact Weyl–Heisenberg SICs in eleven dimensions between 77 and 100*](paper/exact-sics.pdf)
([LaTeX source](paper/exact-sics.tex)) describes the solutions and proves that they are exact.

| d | derived from Scott's | squared overlap | field H | cycle lengths |
|---:|---|---|---|---|
| 77 | 77a | 1/78 | degree 16, contains √1443 | 2, 2, 3, 3, 5, 8 |
| 81 | 81a | 1/82 | degree 24, contains √1599 | 2, 27, 27 |
| 82 | 82a, b, c | 1/83 | degree 12, contains √6557 | 3, 5, 7, 16 |
| 85 | 85a, b, c, d | 1/86 | degree 8, contains √1763 | 8, 9, 32 |
| 87 | 87f, g, h, k | 1/88 | degree 8, contains √462 | 2, 3, 5, 7, 8 |
| 88 | 88a | 1/89 | degree 8, contains √7565 | 2, 3, 4, 4, 5, 8 |
| 90 | 90a | 1/91 | degree 8, contains √7917 | 2, 2, 3, 3, 3, 3, 8 |
| 92 | 92a | 1/93 | degree 12, contains √8277 | 2, 2, 2, 3, 11, 16 |
| 94 | 94a | 1/95 | degree 16, contains √8645 | 3, 23, 32 |
| 96 | 96a | 1/97 | degree 16, contains √9021 | 2, 2, 3, 16, 16 |
| 100 | 100a | 1/101 | degree 8, contains √9797 | 2, 2, 2, 3, 5, 5, 8 |

The overlaps are rational functions, with coefficients in `H`, of the roots of a few polynomials over
`H`. The roots of each polynomial form a cycle, on which the Galois group over `H` acts by shifts. The last
column gives the lengths of these cycles. Where several of Scott's orbits are listed, all of them were used
to find the numbers, and the file selects one solution.

## Checking the proof

With Python 3.12:

```bash
pip install -r requirements.txt
python verify.py --jobs 4 data/sic90.json.gz
```

This takes between half a minute and an hour, depending on the dimension; 87 and 90 are the quickest.
The [Verify workflow](.github/workflows/verify.yml) runs the check for every file on GitHub.

The proof uses one principle: an algebraic integer whose conjugates all have absolute value less than 1
is zero. For each identity that has to be proved, the program multiplies the difference of the two sides by
a common denominator and bounds all conjugates of the result with interval arithmetic. [METHOD.md](METHOD.md) gives the full argument, together
with the file format. It relies on no conjecture and on no numerical solution. The only dependency is
[python-flint](https://github.com/flintlib/python-flint).

## Printing a fiducial vector

```bash
python fiducial.py --digits 50 data/sic90.json.gz
```

prints the coordinates of `ψ` to any number of digits, and then computes all `d²−1` overlaps directly
from the printed vector.

## Relation to other work

- **Numerical solutions.** All eleven files were derived from the numerical fiducials of
  A. J. Scott, [*SICs: Extending the list of solutions*](https://arxiv.org/abs/1703.03993).
- **Exact solutions from numerical ones.** The approach is that of M. Appleby, T.-Y. Chien,
  S. Flammia and S. Waldron, [arXiv:1703.05981](https://arxiv.org/abs/1703.05981). The structure of the
  number fields is described by M. Appleby, S. Flammia and G. Kopp,
  [arXiv:2501.03970](https://arxiv.org/abs/2501.03970), and in the work cited there.
- **Other dimensions.** M. Grassl has reported exact solutions in many dimensions
  ([slides](https://ticmeet.com/assets/archivos/d6f1d9b8-d39f-4888-925a-7eb81c4905cc/Grassl.pdf), 2025),
  including 61–63, 65, 67, 73, 74, 76, 78–80, 84, 86, 91, 93, 95 and 97–99. The
  [group of H. Yamasaki](https://github.com/Hayata-Yamasaki-Group/sic-povm) gives exact solutions in
  dimensions 64, 128 and 256. B. Varadarajan, [arXiv:2612.04533](https://arxiv.org/abs/2612.04533), gives
  59, 71, 83 and 89. A working paper in the
  [Wolfram QuantumFramework repository](https://github.com/WolframResearch/QuantumFramework) treats 58,
  60, 66, 68, 69, 70, 72 and 75, among others.
- **Existence.** D. Radchenko and C. Wheeler have announced a proof that SICs exist in every dimension
  ([manuscript](https://www.danrad.net/papers/stark-reciprocity.pdf)). The files here give explicit
  solutions and do not use that result.

We know of no earlier explicit exact solution in the eleven dimensions above. If you do, please open an
issue and it will be cited here.

## Use of AI tools

The exact solutions were found with the assistance of GPT-6.2 Astra (OpenAI). The common file format, the
programs and the proof in `METHOD.md` were produced with the assistance of Claude (Anthropic). The author
takes full responsibility for the content.

## License

The data and the text are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), the
programs under the [MIT License](LICENSE). These licenses do not cover the paper in `paper/`.
