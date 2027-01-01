# Real zeros of random modular forms

[![arXiv](https://img.shields.io/badge/arXiv-2612.43914-b31b1b.svg)](https://arxiv.org/abs/2612.43914)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25667264.svg)](https://doi.org/10.5281/zenodo.25667264)

Reproducibility code for Section 6 and Appendix A of
*[On the Expected Number of Real Zeros of Random Modular Forms](https://arxiv.org/abs/2612.43914)*
by [Recep Özkan](https://orcid.org/0000-0002-6088-3496).

At weight 36, the expected number of distinct real zeros lies strictly between **1.89426429173** and **1.89426429175**. The count excludes the cusp. The scripts compute their inputs from Fourier expansions and require no external data.

## Reproduce the calculation

The tested environment uses Python 3.12.16 and the package versions in `requirements.txt`. From the directory containing the scripts, create a virtual environment and activate it.

```sh
python -m venv .venv
source .venv/bin/activate
```

In Windows PowerShell, use `.\.venv\Scripts\Activate.ps1` for the activation step. Then run the following commands in order.

```sh
python -m pip install -r requirements.txt
python check36.py
python certify36.py
python certify36.py --repeat
```

Run `check36.py` with Python assertions enabled. The checks in `certify36.py` are independent of Python's assertion settings. Use the results only if the corresponding run finishes normally without an exception or a non-finite ball. The scripts print results to the terminal.

## Read the output

| Command | Method | Expected result |
| --- | --- | --- |
| `python check36.py` | NumPy and SciPy, floating-point quadrature | The last two values agree to about 1.894264292. |
| `python certify36.py` | Arb at 256-bit precision, 52 Fourier modes and 40 nodes per Gram matrix panel | The Bernstein and quadrature enclosures pass the checks below. |
| `python certify36.py --repeat` | Same implementation with 56 Fourier modes and 44 nodes per Gram matrix panel | Both checks pass again. |

### Certified enclosures

The script `certify36.py` uses only python-flint and the Python standard library. The printed matrix is the Petersson Gram matrix of the rescaled basis in Section 6.1 multiplied by 10¹⁸. Both integration methods use its interval enclosure.

- The Bernstein computation uses 4,096 subintervals on each chart and verifies the bounds (1.8759, 1.9127).
- Validated Gauss–Legendre quadrature verifies the narrower bounds (1.89426429173, 1.89426429175). See Appendix A for the truncation and quadrature error estimates.
- The three entries on the `Arcs` line correspond to the imaginary axis, the vertical line at real part 1/2 and the circular arc, in that order. Their sum appears on the `Total` line.
- The last three rows reproduce Table 1 at heights 2, 3 and 4. Each row gives the height, the common leading term, the two tails T+ and T−, and the ratios of the respective tails to the common leading term. T+ corresponds to the imaginary axis.

### Floating-point check

The script `check36.py` compares the real-root density formula and the quadratic discriminant formula using a common numerical Gram matrix. It repeats the computation at two resolutions. These checks do not certify digits.

## Citation

The software metadata are in [CITATION.cff](CITATION.cff). Please cite the version used for your calculations.

## License

The code and documentation in this repository are distributed under the [MIT License](LICENSE).
