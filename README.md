# Bernstein Polynomial Approximation

A Python implementation for approximating any continuous function $f(x)$ on a closed interval $[a, b]$ using **Bernstein polynomials** until the uniform approximation error drops below a user-defined tolerance $\varepsilon$.

## Mathematical Background

For a continuous function $f: [a, b] \to \mathbb{R}$, the $n$-th degree Bernstein polynomial is defined as:

$$B_n(f; x) = \sum_{k=0}^{n} f\left(a + \frac{k}{n}(b - a)\right) \binom{n}{k} \left(\frac{x - a}{b - a}\right)^k \left(1 - \frac{x - a}{b - a}\right)^{n - k}$$

The program iteratively increases the polynomial degree $n = 1, 2, 3, \dots$ and computes the uniform (Chebyshev) norm of the error on $[a, b]$:

$$\Vert{}f - B_n(f)\Vert{}_\infty = \max_{x \in [a, b]} \vert{}f(x) - B_n(f; x)\vert{}$$

The search stops at the minimal degree $n$ satisfying $\Vert{}f - B_n(f)\Vert{}_\infty < \varepsilon$. To avoid floating-point overflow for large values of $n$, binomial coefficients and basis polynomials are evaluated in log-space using `math.lgamma`.

## Features

- **Interactive Input:** Accepts custom functions $f(x)$, interval endpoints $a, b$ (including symbolic constants like `pi` and `e`), and accuracy threshold $\varepsilon$ directly via user input.
- **Safe Expression Parser:** Supports standard math functions (`sin`, `cos`, `tan`, `exp`, `log`, `sqrt`, `abs`, etc.) as well as `^` and `**` exponentiation.
- **Numerical Stability:** Uses logarithmic computation to handle high-degree polynomials without overflow.
- **Dual Visualization:** Plots both the original function $f(x)$ alongside $B_n(f; x)$, and the pointwise absolute error $\vert{}f(x) - B_n(f; x)\vert{}$ relative to the $\varepsilon$ threshold.

## Requirements

- Python 3.8+
- `numpy`
- `matplotlib`

Install the dependencies with:

```bash
pip install numpy matplotlib
