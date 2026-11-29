# mathr — Rust Math Library, CLI Calculator & Web Notebook

[![crates.io](https://img.shields.io/crates/v/mathr.svg)](https://crates.io/crates/mathr)
[![docs.rs](https://docs.rs/mathr/badge.svg)](https://docs.rs/mathr)
[![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](LICENSE)

**mathr** is a pure-Rust mathematics library and command-line calculator for symbolic and numerical computation — built from scratch with zero external math dependencies. It includes a Jupyter-like web notebook with KaTeX math rendering, step-by-step solving, and exact fraction arithmetic.

## Table of Contents

- [Features](#features)
- [Quick Start](#quick-start)
- [CLI Usage](#cli-usage)
- [LaTeX / TeX Input](#latex--tex-input)
- [REPL](#repl)
- [Web Notebook](#web-notebook)
- [Crate API](#crate-api)
- [Modules](#modules)
- [Dependencies](#dependencies)
- [License](#license)

## Features

### Symbolic Computation
- **Symbolic differentiation** — product, quotient, chain rules; partial derivatives, gradients, implicit differentiation (`idiff`), and higher-order `diff … [order]` / `d/dx`
- **Vector products** — numeric `dot` and `cross` on comma-separated component lists (2-D or 3-D)
- **Symbolic integration** — polynomial, exponential, trigonometric, and inverse-trigonometric primitives; factors free of the integration variable are pulled out (`∫ a·x dx = a·x²/2`)
- **Explicit variable selection** — `diff`, `integrate`, `solve`, `taylor`, and `limit` accept a trailing `for <var>` that names the free variable (`diff y*x^2 for y` → `x^2`)
- **Algebraic simplification** — constant folding and algebraic identity simplification; `sqrt`/`cbrt`/`log2`/`log10`/`abs` fold **only when exact** (`sqrt(16)` → 4, `sqrt(2)` stays `sqrt(2)`)
- **Taylor series** — symbolic expansion around any point
- **Laurent series** — expansion around poles with negative powers
- **Exact rational arithmetic** — `Rational` type with GCD reduction; expressions with integer fractions evaluate exactly (e.g. `\frac{1}{2} + \frac{3}{4}` → `5/4`). Overflow is checked and saturated, never wrapped

### Numerical Computation
- **Numerical calculus** — high-order finite-difference derivatives, trapezoidal / Simpson's / adaptive quadrature, **Romberg with Richardson extrapolation**; the integrators **probe the domain** and name the offending point instead of returning `NaN`
- **FFT** — Cooley–Tukey radix-2: forward, inverse, 2D, real-input, magnitude / power spectra, convolution, cross-correlation, window functions (Hann, Hamming, Blackman, Rectangular)
- **Equation solving** — bisection, Newton–Raphson, secant, Durand–Kerner polynomial roots, **Newton's method for nonlinear systems**, VAS root isolation, **all-roots sign scan** (`nsolve`, with pole rejection)
- **ODE solvers** — Euler, RK4, RK4 systems, adaptive RKF45
- **Monte Carlo integration** — 1-D and N-D with reproducible LCG and standard error
- **Fourier series** — numerical coefficient computation via Simpson's rule

### Linear Algebra
- **Matrix operations** — arithmetic, determinant, inverse, linear-system solver, trace, transpose, rank (scale-relative pivoting: tiny-scaled matrices keep their determinant)
- **Exact linear systems** — `msolve 2x + y = 5; x + 3y = 10` → `x = 1, y = 3`: solves 2–4 equations in exact rational arithmetic (never a decimal approximation)
- **LU decomposition** with partial pivoting
- **Cholesky decomposition** `A = L·Lᵀ` for SPD matrices
- **SVD** `A = U · Σ · Vᵀ` via one-sided Jacobi rotations
- **Eigenvalue solvers** — power iteration, symmetric QR algorithm (Householder + Wilkinson shift)
- **Hessenberg** and **real Schur decomposition**
- **Tikhonov regularisation** for ill-conditioned and rectangular systems

### Number Theory
- GCD, LCM, primality (trial + **Miller–Rabin**), factorization, sieve of Eratosthenes
- Binomial coefficients, factorial, Fibonacci (fast doubling), Euler's totient
- **Chinese Remainder Theorem**, modular exponentiation, modular inverse
- **Jacobi symbol**, **continued fractions**, **linear Diophantine solver**, **discrete logarithm** (baby-step giant-step)
- **Big integers** — arbitrary-precision primality, factorization (Pollard's rho), factorial, Fibonacci, binomial, modular exponentiation, totient via `num-bigint`. REPL commands `fact`, `fib`, `binom`, `is-prime` and `factor` auto-upgrade to BigInt on overflow (no separate "big" command needed for these)
- **Number bases** — exact conversion to binary/octal/decimal/hex or any base 2–36 via `base <n> <target>` (e.g. `base 255 hex` → `FF_16`), carried in arbitrary precision so large values convert losslessly
- **Automatic differentiation** — dual numbers for exact forward-mode AD; derivatives, gradients, and Jacobians of arbitrary compositions
- **MathML** — W3C Presentation MathML export and import for interchange with Word, web browsers, and other CAS systems. Notebook supports MathML cells (input is MathML, imported to Expr and evaluated). Web UI has a "Show MathML" toggle to display MathML output alongside KaTeX rendering.
- **LaTeX output** — `latex <expr>` renders an expression as TeX (`latex x^2/2` → `\frac{x^{2}}{2}`); the output round-trips, so it can be fed straight back into mathr.
- **Expression serialization** — convert `Expr` to and from three interchangeable textual formats: S-expressions (`(add (mul (num 2) (var x)) (num 1))`), JSON (`{"t":"add",...}`), and RPN (`2 x * 1 +`). All round-trip via `Expr::equals`. Useful for persistence, interop, and pipe-friendly shell workflows. `serialize <fmt> <expr>` and `serialize <fmt> import <text>` REPL commands.
- **Lean 4 export** — render expressions as Lean 4 terms over `ℝ` for proof assistants (requires Mathlib): exact ascribed literals, monoid `^` for integral exponents, `Real.*` function mapping, and a `lean <expr>` REPL command that prints a self-contained file (`import Mathlib` + `noncomputable def` with variable binders). `to_lean` / `to_lean_doc` for library use.
- **Interval arithmetic** — rigorous bounds on computations over the `Expr` AST. Assign variables to intervals `[lo, hi]` and get guaranteed bounds on the result. Tracks extrema for trig functions, handles zero-crossings for even powers, and supports the full elementary function set. `interval <expr> with <var>=[lo,hi],...` REPL command. Pure Rust, no deps.
- **Arbitrary-precision decimals** — evaluate expressions to N significant digits (up to 1000) with correctly-rounded results: π (Machin), e, sqrt, exp, ln, log, trig, and powers, all with 10 guard digits and argument reduction. `dec <expr> [prec <n>] [with <var>=<val>,...]` REPL command; `bigdec` module for library use.
- **Symbolic limits** — `lim x→a f(x)` for finite points and ±∞ via direct substitution, L'Hôpital's rule (recursive, for 0/0 and ∞/∞), and numeric probing with pole/divergence detection (the two sides are probed separately; a pole is detected by the samples *growing* toward the target). `limit <expr> [<var>] <point>` REPL command with step-by-step output in the notebook.
- **Complex-number evaluation** — evaluate any expression over `ℂ`: `i` as a literal (`1 + 2i`), principal-branch `ln`/`sqrt`/powers/trig, exact integer powers, `exp(i*pi) = -1`. `cval <expr> [with <var>=<val>,...]` REPL command; `ceval` module (`eval_complex`) for library use.
- **Summation & product (Σ/∏)** — evaluate `sum <expr> [<var>] <a> <b>` / `prod <expr> [<var>] <a> <b>` over integer bounds with O(1) closed forms (arithmetic series, Faulhaber `k²`/`k³`, geometric), exact rational accumulation (`Σ 1/k = 7381/2520`), and f64 fallback; empty ranges give 0 / 1.
- **Symbolic polynomial solving (deg ≤ 4)** — `qsolve` via `to_poly`: quadratics use the discriminant (exact rationals, **exact radicals** like `sqrt(2)`, complex `i`-literal roots, or numeric snap); cubics/quartics with integer coefficients use rational-root deflation in exact arithmetic, then numeric roots when needed. Repeated roots are listed once, and degenerate equations are reported distinctly ("every value is a solution" vs "no solution"). `qsolve <expr> [= rhs]` REPL command with step-by-step output.
- **Polynomial expansion** — `expand (x+1)^3 → x^3 + 3*x^2 + 3*x + 1`: distributes products and integer powers into collected multivariate polynomials; non-polynomial factors stay intact. `expand` REPL command; `poly::to_poly`/`poly_to_expr` for library use.
- **Univariate expansion** — `expand-in (x + sin(y))^2 for x → x^2 + 2*sin(y)*x + sin(y)*sin(y)`: expands in one variable only, treating everything else as an opaque *exact* coefficient (never rounded to a float).
- **Partial fractions** — SymPy-style `apart`: decomposes rational functions into a quotient plus fractions over linear and irreducible quadratic denominators. **Exact** cover-up rule when the denominator has distinct rational roots (`1/(x²−1)` → `1/2/(x−1) − 1/2/(x+1)`); numeric factorization + linear solve otherwise. `apart <expr> [<var>]` REPL command with step-by-step output in the notebook.
- **Condition number & nullspace** — `cond <rows>` gives the 2-norm condition number from the SVD (singular matrices report `inf`); `null <rows>` returns an orthonormal basis of `{x : A·x = 0}` via the eigendecomposition of `AᵀA` (works for wide matrices). `Matrix::condition_number`/`Matrix::nullspace` for library use.
- **Matrix REPL commands** — parity with the unsolve MCP `matrix` tool: `inv <rows>`, `transpose <rows>`, `trace <rows>`, `eigen <rows>` (symmetry checked), `linsolve [A|b]` (augmented matrix). Thin wrappers over the existing `Matrix` public API.
- **Probability distributions & hypothesis tests** — Student-t, chi-squared, F, binomial, Poisson, and uniform distributions (pdf/cdf/pmf), quantile functions for critical values (`normal_ppf`, `student_t_ppf`, `chi2_ppf`, `f_ppf`), and the regularized incomplete beta `beta_inc`. Parametric tests: one-sample / Welch / paired t-tests (`ttest`), chi-squared goodness-of-fit (`chitest`), one-way ANOVA (`anova`). Nonparametric tests: Mann–Whitney U (`mwu`), Wilcoxon signed-rank (`wilcoxon`), Kruskal–Wallis (`kw`), Spearman rank correlation. Bootstrap confidence intervals (`boot mean|median ...`). `qtile <dist> <p> <params...>` REPL command for critical values.
- **Nonlinear curve fitting** — Levenberg–Marquardt least squares with numeric Jacobians, damping strategy, and parameter standard errors. Fits any expression model: `fit a*exp(-b*x) with a=1, b=1 x1 y1 ...` REPL command; `curve_fit` for library use with closures.
- **Logistic regression** — binary classification via IRLS with Wald standard errors, stable log-likelihood, and `predict_proba`. `logit <y...> with <x1...> [| <x2...>]` REPL command. Validated against closed-form empirical-logit solutions on balanced grouped designs.
- **Stiff ODE solvers** — backward Euler (L-stable), implicit trapezoidal (A-stable, 2nd order), and BDF2 (A-stable, 2nd order, trapezoidal startup) for systems, with per-step Newton iteration and numeric Jacobians. Handles stiff problems far beyond explicit-method stability limits (Robertson problem conserved to 1e-10).
- **Monotone interpolation (PCHIP)** — piecewise cubic Hermite (Fritsch–Carlson) that interpolates knots exactly, never overshoots the local data range, and is C¹ smooth. `pchip x1 y1 ... x_at` REPL command; `Pchip` type for library use.
- **B-spline & Hermite interpolation** — clamped B-spline interpolants via Cox–de Boor basis + de Boor evaluation (cubic with knot-averaged knots, automatic degree reduction for few points) and piecewise cubic Hermite with user-supplied slopes. `bspline x1 y1 ... x_at` and `hermite x1 y1 d1 ... x_at` REPL commands; `BSpline`/`basis_function`/`CubicHermite` for library use.
- **Optimization** — derivative-free minimization: golden-section search (1-D brackets) and Nelder–Mead simplex (N dimensions, converged Rosenbrock to 1e-4). `minimize <expr> [var] a b` REPL command; `golden_section`/`nelder_mead` for library use.
- **Sparse matrices & iterative solvers** — CSR/CSC compressed storage built from triplets or dense matrices, matrix–vector products, transposition, sparse×sparse multiplication, a conjugate-gradient solver for symmetric positive-definite systems (with optional Jacobi preconditioning), and BiCGStab for general nonsymmetric systems with Jacobi or ILU(0) preconditioning (exact — 1 iteration — on no-fill matrices). `spcg [jacobi] <rows> | <b...>` and `spbicg [ilu] <rows> | <b...>` REPL commands; `Csr`/`Csc`/`conjugate_gradient`/`conjugate_gradient_jacobi`/`bicgstab`/`bicgstab_ilu`/`Ilu0` for library use.

### Interpolation & Special Functions
- **Interpolation** — Lagrange, Newton, linear, **cubic spline**, **Chebyshev** polynomials and series, **Legendre** polynomials, **Gauss–Legendre quadrature**
- **Special functions** — Gamma, log-Gamma, Beta, erf, erfc, sinc, incomplete gamma P, **Bessel functions** `J_0`, `J_1`, `J_n`, **digamma/trigamma/polygamma**, **harmonic numbers**, **Riemann & Hurwitz zeta**, **elliptic integrals** K, E, F(φ,k), E(φ,k)
- **Fast math** — Chebyshev-based approximations of `sin`, `cos`, `tan`, `exp`, `log`, `sqrt`, `pow` with argument reduction (~1e-12 accuracy)

### Input & Output
- **LaTeX / TeX input** — parse `\frac`, `\dfrac`, `\tfrac`, `\sqrt`, `\sqrt[n]{x}`, `\sin^n(x)`, `\pi`, `\left(\right)`, `^{...}`, `\Gamma`, `\log_2`, and more; supports `$...$`, `$$...$$`, `\[...\]`, `\(...\)` delimiters
- **Unicode math input** — `×` `÷` `−` `π` `τ` `∞` `√` `∛` and superscript exponents (`x²`, `x⁻¹`, `xⁿ`) are normalized to ASCII before parsing
- **Interactive REPL** — rustyline-powered with history, variable/function bindings
- **Expression parser** — recursive-descent, implicit multiplication, scientific notation, 30+ built-in functions
- **PNG plotting** — line, multi-series, scatter via `plotters`
- **Web notebook** — Jupyter-like UI with KaTeX math rendering, step-by-step solving, exact fraction arithmetic, `.mnb` file format, cell-based evaluation
- **MCP server** — Model Context Protocol over stdio (JSON-RPC 2.0); 16 tools let an AI agent drive the engine directly

## Quick Start

```bash
cargo install mathr
```

Or build from source:

```bash
git clone https://github.com/yingkitw/mathr.git
cd mathr
cargo build --release
```

## CLI Usage

Just pass a string — `mathr` figures out what to do:

```bash
mathr "sin(pi/4) + 2^3"               # evaluate an expression
mathr "-3^2"                          # → -9 (unary minus binds looser than ^)
mathr "(-3)^2"                        # → 9  (parenthesized negative base)
mathr "gamma(0.5)"                    # special functions
mathr "diff x^3 + 2*x^2"              # symbolic derivative
mathr "diff y*x^2 for y"              # name the variable explicitly → x^2
mathr "integrate sin(x)"              # symbolic integration → -cos(x)
mathr "integrate a*x for x"           # free factor pulled out → a*x^2/2
mathr "simplify 2*x + 3*x + 0"        # algebraic simplification
mathr "solve x^2 - 4"                 # find roots (Newton–Raphson)
mathr "x^2 - 4 = 0"                    # a bare equation routes to the solver → x = 2, x = -2
mathr "nsolve sin(x) x -7 7"           # find ALL roots by scanning (0, ±π, ±2π)
mathr "int sin(x) 0 pi"               # numerical integral over [0, π]
mathr "int sin(x) from 0 to pi/2"     # bounds may be expressions
mathr "romberg sin(x) 0 3.14159"      # Romberg-integral of sin on [0, π]
mathr "taylor exp(x) 0 5"             # Taylor series (5 terms around 0)
mathr "poly-roots 1 -5 6"             # polished real roots (Durand–Kerner; repeated roots deduplicated)
mathr "fft 1 0 -1 0 1 0 -1 0"         # FFT magnitude spectrum
mathr "conv 1 2 3 x 1 1"              # convolution (x separates signals)
mathr "stats 1 2 3 4 5 6 7 8"         # descriptive statistics

# Matrix operations (rows separated by `|`)
mathr "lu 1 2 3 | 4 -6 0 | -2 7 2"                    # LU decomposition
mathr "cholesky 4 12 -16 | 12 37 -43 | -16 -43 98"    # Cholesky decomposition
mathr "eig 2 1 | 1 2"                                 # dominant eigenpair
mathr "svd 1 2 | 3 4 | 5 6"                           # SVD (rectangular OK)
mathr "det 1 2 | 3 4"                                # matrix determinant

# Interpolation
mathr "spline 0 0 1 1 2 4 3 9 1.5"    # cubic spline at x=1.5
mathr "chebyshev 5 0.3"                # Chebyshev T_5(0.3)
mathr "legendre 5 0.3"                 # Legendre P_5(0.3)

# Number theory
mathr "gcd 48 36"                                         # GCD
mathr "is-prime 97"                                       # primality test
mathr "factor 360"                                        # prime factorization
mathr "base 255 hex"                                      # → FF_16 (exact, any base 2–36)
mathr "fib 50"                                            # Fibonacci
mathr "mr-prime 2305843009213693951"                     # Miller–Rabin
mathr "jacobi 5 7"                                        # Jacobi symbol
mathr "cf 22 7"                                           # continued fraction
mathr "diophantine 3 5 7"                                 # linear Diophantine
mathr "dlog 2 27 101"                                     # discrete log

# Special functions
mathr "bessel_j(2, 5)"                                   # Bessel J_2(5)

# Plot to PNG
mathr "plot sin(x) -6.28 6.28 wave.png"

echo "sin(pi/2)" | mathr       # read from stdin
mathr                         # interactive REPL

# Web notebook (Jupyter-like UI)
mathr notebook                 # open web UI at http://127.0.0.1:3000
mathr notebook examples/notebooks/demo.mnb   # load a notebook file
mathr notebook examples/notebooks/demo.mnb 8080  # custom port

# MCP server — drive mathr from an AI agent (JSON-RPC 2.0 over stdio)
mathr mcp
```

## LaTeX / TeX Input

`mathr` accepts LaTeX math formulas — with or without Markdown delimiters:

```bash
mathr "\frac{1}{2} + \frac{3}{4}"           # → 5/4 (exact fraction)
mathr "$\sin(\pi / 4)$"                     # → 0.7071...  (inline $...$)
mathr "$$\sqrt{16} + \cos(\pi)$$"           # → 3          (display $$...$$)
mathr "\[\frac{x^2 - 4}{1}\]"               # → evaluate with \[...\]
mathr "\(\log_2{8}\)"                       # → 3          (\(...\) inline)
mathr "2 \cdot 3 + 4"                       # → 10
mathr "\left( 1 + 2 \right) \cdot 3"        # → 9
mathr "\Gamma{0.5}"                         # → 1.7724...  (√π)
mathr "diff \sin(x^2)"                      # → cos(x^2)*2*x
mathr "solve $\frac{x^2 - 4}{1}$"           # → root ≈ 2
mathr "\frac{x^2 - 1}{x - 1}"              # → (x^2 - 1)/(x - 1) (simplify on unbound vars)
mathr "\dfrac{1}{2}"                      # → 0.5          (\dfrac = \frac)
mathr "\tfrac{3}{4}"                      # → 0.75         (\tfrac = \frac)
mathr "\sqrt[3]{8}"                       # → 2            (n-th root)
mathr "\sin^2(x)"                         # → sin(x)^2     (function power)
```

**Supported delimiters**: `$...$`, `$$...$$`, `\[...\]`, `\(...\)`, or raw TeX with no delimiters.

**Supported TeX commands**: `\frac`, `\dfrac`, `\tfrac`, `\sqrt`, `\sqrt[n]{x}`, `\pi`, `\tau`, `\infty`, `\cdot`, `\times`, `\left(`, `\right)`, `^{...}`, `\sin`, `\cos`, `\tan`, `\arcsin`, `\arccos`, `\arctan`, `\sinh`, `\cosh`, `\tanh`, `\exp`, `\ln`, `\log`, `\log_2`, `\log_{10}`, `\Gamma`, `\operatorname{...}`, `\text{...}`.

## Unicode Math Input

Unicode math symbols are normalized to ASCII before parsing, so you can type
them directly:

```bash
mathr "2×3"            # → 6              (× is U+00D7)
mathr "6÷2"            # → 3              (÷ is U+00F7)
mathr "−5"             # → -5             (− is U+2212, not a hyphen)
mathr "π"              # → 3.14159...     (π is U+03C0)
mathr "√2"             # → 1.41421...     (√ is U+221A)
mathr "∛8"             # → 2              (∛ is U+221B)
mathr "x²"             # → x^2            (superscript 2)
mathr "x⁻¹"            # → x^(-1)         (superscript minus one)
mathr "xⁿ"             # → x^(n)          (superscript n)
mathr "√(x² + 1)"      # → sqrt(x^2 + 1)
```

Unmapped glyphs are passed through unchanged, so a genuine typo still reports
the real error.

## REPL

The interactive REPL supports variable bindings, function definitions, and all commands:

```
mathr> sin(pi/4)
0.7071067812
mathr> let x = 3
mathr> x^2 + 1
10
mathr> fn f(x) = x^2 + 2*x + 1
mathr> f(5)
36
mathr> diff sin(x^2)
2*x*cos(x^2)
mathr> integrate sin(x)
-cos(x)
mathr> taylor exp(x) 0 5
1 + x + 0.5*x^2 + 0.1666666667*x^3 + 0.0416666667*x^4
mathr> romberg sin(x) 0 3.14159
2
mathr> svd 1 2 | 3 4 | 5 6
σ = [9.525518, 0.514301]
mathr> det 1 2 | 3 4
det = -2
mathr> fast sin 1.5
fast sin(1.5) = 0.997495  (exact: 0.997495, err: 0e0)
mathr> big prime 1000000007
1000000007 is prime
mathr> big fact 25
25! = 15511210043330985984000000
mathr> big fib 100
F_100 = 354224848179261915075
mathr> fact 25
15511210043330985984000000
mathr> fib 100
354224848179261915075
mathr> binom 100 50
100891344545564193334812497256
mathr> factor 360
2^3 · 3^2 · 5
mathr> 5!
120
mathr> 20!
2432902008176640000
mathr> |-5|
5
mathr> 7 mod 3
1
mathr> gcd(12, 8)
4
mathr> C(5, 2)
10
mathr> \binom{5}{2}
10
mathr> mathml x^2 + 1
<math xmlns="http://www.w3.org/1998/Math/MathML"><mrow><msup><mi>x</mi><mn>1</mn></msup><mo>+</mo><mn>1</mn></mrow></math>
mathr> mathml import <mfrac><mn>1</mn><mn>2</mn></mfrac>
1/2
mathr> serialize sexpr 2*x + 1
(add (mul (num 2) (var x)) (num 1))
mathr> serialize json x^2
{"t":"pow","a":{"t":"var","v":"x"},"b":{"t":"num","v":2}}
mathr> serialize rpn import 2 x * 1 +
2*x + 1
mathr> interval x^2 + 1 with x=[-2,3]
[1, 10]
mathr> interval sin(x) with x=[0,6.283185307179586]
[-1, 1]
mathr> qr 12 -51 4 | 6 167 -68 | -4 24 -41
QR ok (max reconstruction error = 0.00e+00)
Q =
...
R =
...
mathr> ad sin(x^2) at x=1.5
f(x) = 0.997495,  f'(x) = -0.313312
mathr> ad grad x^2 + y^3 with x=2,y=3
∇f = [∂f/∂x = 4, ∂f/∂y = 27]
mathr> big modpow 2 100 1000000007
2^100 ≡ 97637128 (mod 1000000007)
mathr> quit
```

## Web Notebook

Launch a Jupyter-like web notebook with KaTeX math rendering:

```bash
mathr notebook                        # open web UI at http://127.0.0.1:3000
mathr notebook examples/notebooks/demo.mnb      # load a notebook file
mathr notebook examples/notebooks/demo.mnb 8080 # custom port
```

### Example Notebooks

| File | Topics |
|------|--------|
| `examples/notebooks/demo.mnb` | General overview |
| `examples/notebooks/calculus.mnb` | Differentiation, integration, Taylor series, gradients |
| `examples/notebooks/fractions.mnb` | Exact fraction arithmetic with `\frac` and `rat` |
| `examples/notebooks/solving.mnb` | Root finding, polynomial roots, simplification |
| `examples/notebooks/linear_algebra.mnb` | LU, Cholesky, SVD, eigenvalues, FFT, stats |
| `examples/notebooks/number_theory.mnb` | GCD, primality, factorization, Diophantine, discrete log |
| `examples/notebooks/special_functions.mnb` | Gamma, erf, Bessel, sinc |
| `examples/notebooks/latex_demo.mnb` | LaTeX/TeX input with `\sin`, `\frac`, `\Gamma` |
| `examples/notebooks/series_interp.mnb` | Taylor/Laurent series, splines, Chebyshev, Legendre |
| `examples/notebooks/notebook_features.mnb` | Shared context, text cells, inline plots, Markdown, execution counters |

### Notebook Features

- **Shared context across cells** — variables and functions defined in one cell (via `let`/`fn`) are available in subsequent cells, just like Jupyter
- **Cell types** — Math cells (evaluated with KaTeX rendering) and Text cells (Markdown-rendered documentation)
- **Inline plots** — `plot` commands render PNG images directly in the notebook (no file management)
- **Cell management** — add, delete, duplicate, move up/down, and toggle cell type
- **Execution status** — each cell shows running/done/error status with `In [n]:` execution counters
- **Context panel** — collapsible panel showing all bound variables and user functions
- **Reset & Run All** — resets the shared context and re-evaluates all cells in order
- **Responsive layout** — mobile/tablet breakpoints wrap the toolbar and cell actions; touch-friendly controls and safe-area insets
- **Markdown rendering** — text cells render Markdown (headings, lists, code, blockquotes) via marked.js
- **KaTeX math rendering** — input expressions and output results rendered as math notation
- **Step-by-step solving** — shows intermediate steps for `diff`, `solve`, `taylor`, `integrate`, `simplify`, `rat`, `laurent`
- **Exact fraction arithmetic** — `\frac{1}{2} + \frac{3}{4}` evaluates to `5/4`, not `1.25`
- **Live input preview** — each cell shows a rendered math/Markdown preview as you type
- **Save / load** — `.mnb` JSON file format with cells of TeX/math input and evaluated output
- **Keyboard shortcuts** — Shift/Cmd/Ctrl+Enter to run a cell, Alt+Enter to run and add a new cell

### `.mnb` File Format

```json
{
  "cells": [
    { "id": 0, "input": "let x = 5", "output": "x = 5", "cell_type": "math" },
    { "id": 1, "input": "x * 3", "output": "= 15", "cell_type": "math" },
    { "id": 2, "input": "# My Notes", "output": "# My Notes", "cell_type": "text" }
  ]
}
```

### REST API

| Method | Path | Description |
|--------|------|-------------|
| `GET` | `/` | Serve web UI HTML |
| `POST` | `/api/eval` | Evaluate expression (updates shared context); returns `{input, output, steps}` |
| `GET` | `/api/notebook` | Get current notebook as JSON |
| `POST` | `/api/notebook` | Replace notebook state (auto-saves to file) |
| `POST` | `/api/save` | Save notebook to file |
| `POST` | `/api/reset` | Reset the shared evaluation context |
| `GET` | `/api/context` | Get current variables and user functions |

## MCP Server

`mathr mcp` runs a [Model Context Protocol](https://modelcontextprotocol.io)
server over stdio, so an AI agent can drive mathr's engine directly.

```bash
mathr mcp
```

Point an MCP client at it:

```json
{
  "mcpServers": {
    "mathr": { "command": "mathr", "args": ["mcp"] }
  }
}
```

The server speaks JSON-RPC 2.0 (protocol version `2025-06-18`), one message
per line, and exposes 16 tools:

| Tool | Arguments | Returns |
|---|---|---|
| `evaluate` | `expression`, `variables?` | exact rational or numeric value |
| `differentiate` | `expression`, `variable?` | derivative |
| `integrate` | `expression`, `variable?` | antiderivative + C |
| `solve` | `equation`, `variable?` | root(s) |
| `nsolve` | `expression`, `variable?`, `from?`, `to?` | all real roots in the interval |
| `simplify` | `expression` | simplified form |
| `expand` | `expression` | expanded polynomial |
| `taylor` | `expression`, `variable?`, `at?`, `terms?` | series |
| `limit` | `expression`, `variable?`, `at?` | limit |
| `poly-roots` | `coefficients` (leading first) | real + complex roots |
| `number-theory` | `operation`, `a`, `b?` | exact integer result |
| `stats` | `data` | descriptive statistics |
| `matrix` | `operation`, `matrix` | matrix result |
| `minimize` | `expression`, `variable?`, `from`, `to` | argmin + minimum |
| `apart` | `expression`, `variable?` | partial fractions |
| `msolve` | `equations` | exact solution of a linear system (2–4 variables) |
| `expand-in` | `expression`, `variable` | expanded in one variable (others become exact coefficients) |

Each tool is a thin wrapper over the same dispatch the CLI uses, so results
never drift from `mathr "<command>"`. Exact rational arithmetic is preserved
(`1/2 + 3/4` → `5/4`), and there is no LLM in the solve path.

## Crate API

```rust
use mathr::prelude::*;

// Evaluate an expression
let val = eval_str("sin(pi/4) + 2^3", &[])?;

// Symbolic differentiation and integration
let expr = Parser::parse("x^3 + 2*x")?;
let deriv = differentiate(&expr, "x")?;
let integr = integrate(&Parser::parse("x^2")?, "x")?;   // x³/3

// FFT magnitude spectrum
let samples = vec![1.0, 0.0, -1.0, 0.0, 1.0, 0.0, -1.0, 0.0];
let mags = mathr::fft::magnitude_spectrum(&samples)?;

// Matrix operations
let m = Matrix::from_rows(&[vec![1.0, 2.0], vec![3.0, 4.0]])?;
let det = m.determinant()?;
let inv = m.inverse()?;
let lu = m.lu()?;
let chol = m.cholesky()?;
let svd = m.svd()?;                              // A = U Σ Vᵀ
let eigen = m.power_iteration(PowerIterOptions::default())?;

// Descriptive statistics
let data = vec![1.0, 2.0, 3.0, 4.0, 5.0];
let s = mathr::stats::summary(&data)?;

// Number theory
let primes = mathr::numtheory::sieve_primes(100);
let fib50 = mathr::numtheory::fibonacci(50);
let is_prime = mathr::numtheory::is_prime_miller_rabin(2305843009213693951, 20);
let cf = mathr::numtheory::continued_fraction(22, 7)?;       // [3; 7]
let j  = mathr::numtheory::jacobi_symbol(5, 7);                // -1
let (x, y) = mathr::numtheory::diophantine(3, 5, 7)?;          // (14, -7)
let dl = mathr::numtheory::discrete_log(2, 27, 101);            // Some(7)

// ODE: solve y' = y, y(0) = 1, on [0, 1]
let y = mathr::ode::rk4(|_t, y| y, 0.0, 1.0, 1.0, 100)?;

// Taylor series expansion
let series = mathr::taylor::taylor_series_str("exp(x)", "x", 0.0, 5)?;

// Interpolation
let pts = vec![(0.0, 1.0), (1.0, 2.0), (2.0, 5.0)];
let y = lagrange_interp(&pts, 0.5)?;
let sp = CubicSpline::new(&[(0.0, 0.0), (1.0, 1.0), (2.0, 4.0), (3.0, 9.0)])?;
let v = sp.eval(1.5);
// Chebyshev series
let coeffs = chebyshev_coefficients(|x| x.sin(), 8);
let y_eval = chebyshev_eval(&coeffs, 0.5);
// Gauss–Legendre quadrature
let (nodes, weights) = gauss_legendre(8);

// Special functions
let g = mathr::special::gamma(0.5);
let j0 = mathr::special::bessel_j0(5.0);
let j5 = mathr::special::bessel_jn(5, 2.0);

// Numerical integration
let integral = mathr::calculus::integrate_romberg(|x| x.exp(), 0.0, 1.0, 10)?;

// Newton's method for nonlinear systems
let system = |x: &[f64]| vec![
    2.0 * x[0] + x[1] - 5.0,
    x[0] + 3.0 * x[1] - 7.0,
];
let sol = mathr::solver::newton_system(system, &[0.0, 0.0], SolveOptions::default())?;
```

## Modules

| Module | Description |
|--------|-------------|
| `expr` | Expression AST (`Expr`) with canonicalization and equality |
| `parser` | Recursive-descent parser with LaTeX/TeX support |
| `eval` | Tree-walking evaluator with `Context` (variables, functions) |
| `simplify` | Constant folding and algebraic identity simplification |
| `symbolic` | Symbolic differentiation (including implicit `idiff`), integration |
| `calculus` | Numerical derivatives, quadrature, gradients, Romberg, Monte Carlo, Fourier series |
| `solver` | Bisection, Newton, secant, polynomial roots, **Newton for systems**, VAS root isolation |
| `fft` | Cooley–Tukey FFT, convolution, cross-correlation, windows |
| `complex` | Generic complex number type |
| `matrix` | Matrix arithmetic, determinant, inverse, solve, **LU**, **QR**, **Cholesky**, **SVD**, **eigenvalues**, rank |
| `stats` | Descriptive statistics, correlation, regression, stochastic primitives |
| `dists` | Probability distributions (t/chi2/F/binom/Poisson/uniform), quantiles (`normal_ppf`, `student_t_ppf`, `chi2_ppf`, `f_ppf`, `beta_inc`) + hypothesis tests (t-tests, chi-squared, ANOVA) |
| `curvefit` | Levenberg–Marquardt nonlinear least squares: `curve_fit`, parameter standard errors, `fit` REPL command |
| `logit` | Logistic regression via IRLS: `logistic_regression`, `predict_proba`, Wald standard errors, `logit` REPL command |
| `stiff` | Stiff ODE solvers: backward Euler (L-stable) + implicit trapezoidal (A-stable, 2nd order) + BDF2 (A-stable, 2nd order) with Newton + numeric Jacobians |
| `pchip` | Monotone cubic Hermite interpolation (Fritsch–Carlson): overshoot-free, knot-exact, C¹ |
| `bspline` | B-spline basis (Cox–de Boor), de Boor evaluation, cubic interpolant via knot averaging, `bspline` REPL command; `CubicHermite` in interpolate |
| `optim` | Derivative-free minimization: `golden_section` (1-D), `nelder_mead` (N-D), `minimize` REPL command |
| `sparse` | CSR/CSC sparse storage: triplets, matvec, transpose, SpGEMM, `conjugate_gradient` (+ Jacobi PCG), `bicgstab` (+ `Ilu0` ILU(0) preconditioning), `spcg`/`spbicg` REPL commands |
| `numtheory` | GCD, LCM, primality, factorization, sieve, CRT, totient, **Jacobi**, **Diophantine**, **continued fractions**, **discrete log** |
| `bigint` | Arbitrary-precision integers: primality (Miller–Rabin), factorization (Pollard's rho), GCD, LCM, factorial, Fibonacci, binomial, mod_pow, totient |
| `autodiff` | Automatic differentiation via dual numbers: `derivative`, `gradient`, `jacobian`, `Dual` type with full arithmetic |
| `serialize` | Expression serialization: S-expressions, JSON, RPN (`to_sexpr`/`from_sexpr`, `to_json`/`from_json`, `to_rpn`/`from_rpn`) — all round-trip via `Expr::equals` |
| `lean` | Lean 4 export (`to_lean`/`to_lean_doc`) — Expr → Mathlib ℝ term or self-contained file |
| `interval` | Interval arithmetic for rigorous bounds: `Interval` type with arithmetic, elementary functions, `eval_interval` over `Expr` AST |
| `ceval` | Complex evaluation of `Expr` ASTs: `eval_complex` (principal branch, `i` literal), `eval_complex_str`, `format_complex`, `cval` REPL command |
| `sumprod` | Σ/∏ over integer bounds: closed forms (arithmetic/Faulhaber/geometric), exact rational loop, `sum`/`prod` REPL commands |
| `qsolve` | Symbolic solve deg ≤ 4: `solve_symbolic` (`to_poly`, rational-root deflation, quadratic/numeric finish), `qsolve` REPL command |
| `bigdec` | Arbitrary-precision decimal arithmetic: `pi`/`e`/`sqrt`/`exp`/`ln`/trig to N significant digits, `eval_decimal` over `Expr` AST, `dec` REPL command |
| `limit` | Symbolic limits: direct substitution, recursive L'Hôpital's rule, numeric probing fallback, limits at ±∞, pole/DNE detection |
| `poly` | Polynomial expansion/collection over `Expr`: multivariate `expand`, `to_poly`/`poly_to_expr` conversions |
| `apart` | Partial fraction decomposition of rational functions (`apart <expr> [var]`): long division, exact cover-up rule for distinct rational roots, numeric factorization otherwise |
| `ode` | Euler, RK4, RK4 systems, adaptive RKF45 |
| `taylor` | Symbolic Taylor series expansion |
| `laurent` | Laurent series expansion around poles |
| `interpolate` | Lagrange, Newton, linear, **cubic spline**, **Chebyshev**, **Legendre**, **Gauss–Legendre** |
| `special` | Gamma, Beta, erf, erfc, sinc, incomplete gamma, **Bessel J_0/J_1/J_n**, **digamma/trigamma/polygamma**, **harmonic**, **zeta/Hurwitz**, **elliptic integrals** K/E/F/E_inc |
| `fastmath` | Chebyshev-based fast approximations of `sin`, `cos`, `tan`, `exp`, `log`, `sqrt`, `pow` |
| `rational` | Exact rational arithmetic (`Rational` type), `eval_rational` for exact AST evaluation |
| `notebook` | `.mnb` notebook format, JSON cells with TeX/math input + output, **cell types** (math/text), **cell reordering**, **shared context** |
| `server` | Minimal HTTP server for web notebook UI (KaTeX rendering, step-by-step solving) |
| `mcp` | Model Context Protocol server over stdio (JSON-RPC 2.0) — 16 tools backed by the REPL dispatch |
| `plot` | PNG plotting via `plotters` |

## Dependencies

| Crate | Purpose |
|-------|---------|
| `clap` | CLI argument parsing |
| `anyhow` | Error handling in binary |
| `thiserror` | Error types in library |
| `rustyline` | REPL line editing with history |
| `plotters` | PNG plot rendering |
| `num-traits` | Numeric trait bounds |
| `num-bigint` | Arbitrary-precision integers |
| `num-integer` | Integer trait methods (mod_floor, is_even) |
| `bigdecimal` | Arbitrary-precision decimal backend for `bigdec` |
| `approx` (dev) | Float comparison in tests |

## Validation

The default test suite (`cargo test`) includes unit tests, integration smoke tests, and doc-sync checks. For **formal-methods-style invariants** (serialize round-trip, canonicalization laws, symbolic vs automatic vs numerical derivatives, exact rational field axioms, Lean term structure on pipeline outputs):

```bash
cargo test --test formal_validation
```

Lean export terms can be structurally checked in library code via `mathr::lean::validate_lean_term`.

**Lean 4 + Mathlib compile check** (optional, not in default CI):

```bash
./scripts/validate_lean4.sh
```

This generates `lean-validation/MathrLeanValidation/Auto.lean` from the golden export corpus (plus symbolic pipeline samples), then runs `lake build` in `lean-validation/`. First run downloads Mathlib via `lake update` and `lake exe cache get` (several GB disk; use `elan` + Lean 4.36).

```bash
MATHR_LEAN4_VALIDATE=1 cargo test --test lean4_compile -- --ignored
```

## License

Apache-2.0

## Links

- [crates.io](https://crates.io/crates/mathr)
- [docs.rs](https://docs.rs/mathr)
- [GitHub](https://github.com/yingkitw/mathr)
- [Report an issue](https://github.com/yingkitw/mathr/issues)