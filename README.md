# NuGA.NET

**Numerical geometric algebra for C# — over real quadratic spaces of *any* signature.**

![.NET 10](https://img.shields.io/badge/.NET-10-512BD4)
![C# 14](https://img.shields.io/badge/C%23-14-68217A)
![MathNet.Numerics](https://img.shields.io/badge/built%20on-MathNet.Numerics-9C27B0)
![License](https://img.shields.io/badge/license-MIT-green)
![Last commit](https://img.shields.io/github/last-commit/ga-explorer/NuGA.NET)
![Repo size](https://img.shields.io/github/repo-size/ga-explorer/NuGA.NET)

NuGA.NET is a C# library for numerical geometric algebra over real quadratic
spaces — Euclidean and anti-Euclidean, but also Lorentzian, Minkowski, Galilean
(degenerate), and fully general symmetric metrics. It computes with **subspaces
(blades)**, **bivectors**, and **similitudes (scaled versors)** using numerical
linear algebra techniques: every blade is a weighted orthonormal frame, every
bivector is an exactly skew-symmetric coefficient matrix, and every
transformation is factorised into reflections.

The approach is a development of Chapter 5 of Daniel Fontijne's 2007 PhD thesis
*Efficient Implementation of Geometric Algebra* ([pure.uva.nl](https://pure.uva.nl/ws/files/4375498/52687_fontijne.pdf)):
the multiplicative, factorised representation with `O(n²)` storage and `O(n³)`
operations, extended to arbitrary — including degenerate — metrics through the
isometry-group route (bivector exponentials and principal logarithms) instead
of versor simplification.

NuGA.NET is the original C# implementation of the NuGA `QuadraticSpaces` library
and the reference for its Python port
[NuGApy](https://github.com/ga-explorer/NuGApy) (`nuga`, NumPy + SciPy); the
`Signals` folder was ported in the opposite direction, from NuGApy back to C#.

## Why NuGA.NET?

- **Arbitrary signature, degeneracy included.** Work in the metric your problem
  actually lives in — Euclidean `R^n`, Minkowski `R^{3,1}`, the degenerate
  Galilean metric of PGA, or any symmetric, possibly singular metric matrix `M`.
  Null directions and semi-Euclidean signatures are first-class citizens, not
  error cases.
- **Numerics first.** Every algorithm carries its numerical tolerance and its
  leading computational cost. The accuracy-critical kernels (dot products,
  sums, norms) are compensated and error-free, and the validation harness
  checks them against extended-precision references.
- **Extended precision built in.** `Float128` and `Float256` software scalar
  types (plus complex and dual-number variants) power the accuracy evaluators
  and are available to user code.
- **A full additive GA as well.** Besides the quadratic-space core, the
  `XGa` layer implements sparse multivector geometric algebra over an
  unbounded basis with arbitrary `Cl(p, q, r)` metric — the same library
  covers both the multiplicative (quadratic spaces) and additive (multivector)
  approaches.
- **Validated, not just tested.** ~36 accuracy evaluators replay every class
  family — spaces, subspaces, bivectors, similitudes, converters, geometry,
  and signals — across dimensions 2–7 and beyond, and the runner is the
  project's own entry point.

## Library map

One console project (`net10.0`), six top-level namespaces, 619 source files:

| Namespace | Contents |
|---|---|
| `NuGA.NET.QuadraticSpaces` | **The NuGA core.** Spaces, subspaces, bivectors, similitudes, converters, geometry (PGA / CGA / affine), signals, and the validation suite. |
| `NuGA.NET.GeometricAlgebra` | `XGa`: sparse additive geometric algebra over an unbounded basis — multivectors, composers, processors (`Euclidean`, `Projective`, `Conformal`, or any `Cl(p,q,r)`), outermorphisms, rotors, subspaces, conformal spaces. |
| `NuGA.NET.LinearAlgebra` | Sparse and fixed-dimension linear algebra: vectors (2D/3D/4D/N-D), linear maps, angles, subspaces, frames. |
| `NuGA.NET.Matrices` | Dense matrix utilities: the real Schur decomposition and matrix functions, `MatrixExp`, orthogonal factorisations, skew-symmetric tridiagonal reduction. |
| `NuGA.NET.Scalars` | `Float128` / `Float256` software scalars, complex and dual-number variants, `Float64Scalar`. |
| `NuGA.NET.Structures` | `IndexSet` (basis-blade ids), bit manipulation, permutations, statistics, text utilities. |

## The space families

Five interlocking families cover every real quadratic space, each with its
space, subspace (blade), bivector and similitude classes:

| Family | Metric | Space class |
|---|---|---|
| Grassmann | identity; the Euclidean engine behind the rest | `GrassmannSpace` |
| Euclidean | identity | `EuclideanQuadraticSpace` |
| Canonical | diagonal η ∈ {−1, 0, +1}ⁿ (degenerate allowed) | `CanonicalQuadraticSpace` |
| Sylvester | general symmetric M = Q·diag(s⊙η)·Qᵀ | `SylvesterQuadraticSpace` |
| Witt | signature (p, q) as null pairs + definite tail | `WittQuadraticSpace` |

`GrassmannSpace` is not part of the quadratic-space hierarchy: every quadratic
space *owns* a `GrassmannSpace` engine of the same dimension and tolerance set,
and the four metric families delegate their Euclidean geometry to it. The
companion classes follow one naming pattern — `WittSubspace`, `WittBivector`,
`WittSimilitude`, … — across all five families.

## Quick example

A Minkowski space, a bivector exponential, and back again:

```csharp
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Spaces;

// Signature (3, 1) in Witt layout: one null pair (e_o, e_∞) + a 2-D definite tail.
var space = WittQuadraticSpace.Minkowski(4);

// A bivector from the outer product of two vectors: B = a ∧ b.
var a = RealVector.Build.DenseOfArray(new[] { 1.0, 2.0, 0.5, -1.0 });
var b = RealVector.Build.DenseOfArray(new[] { 0.0, 1.0, 1.0, 2.0 });
var bivector = space.BivectorFromOuterProduct(a, b);

// Exponentiate: the rotor as a similitude (scaled versor).
var rotor = bivector.Exp();

// Map a vector with it, then recover the bivector by the principal logarithm.
var v = RealVector.Build.DenseOfArray(new[] { 1.0, 0.0, 0.0, 0.0 });
var mapped = rotor.MapVector(v);
var logBivector = rotor.GetLogarithmBivector();
```

Blades over a general symmetric metric, with conversions between coordinate
layouts:

```csharp
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Converters;

// A general symmetric, possibly singular metric matrix M:
// SylvesterQuadraticSpace.Sylvester(metricMatrix), or .Diagonal(...) for a
// diagonal one.
var sylvester = SylvesterQuadraticSpace.Diagonal(
    new[] { 1.0, 1.0, 1.0, 0.0 });   // Galilean: last direction is null

// A 2-blade from explicit vectors (orthonormalised on construction).
var plane = sylvester.Subspace(new[] { u, v });

// Convert the same computation to diagonal/canonical coordinates.
var converter = new SymmetricToDiagonalConverter(sylvester);
CanonicalSubspace diagPlane = converter.ToDiagonal((SylvesterSubspace)plane);
```

## Numerics

- **Tolerances scale with dimension.** `NumericalTolerances` is an immutable
  record of five tolerances (zero, geometric, equivalence, rank, convergence).
  Each is stored as a base value and seen by callers as base·√n, modelling the
  √n growth of accumulated rounding errors, so one calibration holds at every
  dimension. Spaces are created with `NumericalTolerances.FromDimensions(n, ε)`
  or per-family factories taking a single tolerance.
- **Compensated and error-free kernels.** Deterministic dot products, Neumaier
  sums, and determinant-sign/`DeterminantData` bookkeeping in
  `QuadraticSpacesUtils`; the `Scalars` layer provides `Float128`/`Float256`
  references that the accuracy evaluators use as oracles.
- **Spectral machinery.** A project-internal real Schur decomposition and
  `RealSchurMatrixFunctions` power the isometry logarithms, the
  eigenvalue-clustered reflection factorisations, and the sparse
  skew-symmetric Schur reduction used by the plane decompositions.

## Geometry on top: PGA, CGA, and affine subspaces

`QuadraticSpaces/Geometry` builds applied models over the metric families:

- **PGA** — `PGaGeometricSpace` over the degenerate Galilean metric
  (last basis vector spans the radical), with `e_0² = 0`.
- **CGA in two coordinate layouts** — `CanonicalCGaGeometricSpace`
  (`e_1..e_n, e_+, e_-`) and `WittCGaGeometricSpace`
  (`e_o, -e_inf, e_1..e_n`), with a shared blade-kind classification
  (`CGaBladeKind`, `CGaBladeEncoding`) and validated conversions between
  layouts.
- **Affine subspaces** — `AffineSubspace` for points, lines, and planes
  outside the origin.

`QuadraticSpaces/Converters` turns every metric-specific computation into a
conjugation of a canonical one: `SymmetricToDiagonalConverter`,
`SymmetricToEuclideanConverter`, `SymmetricToInertiaConverter`,
`BilinearSpaceConverter`, and `WittMetricConverter` (with its own design
note, `WittMetricConverter.md`).

## Vector-valued signals

`QuadraticSpaces/Signals` ports NuGApy's `nuga.signals` back to C#:
batched polar scale-rotations, the vector-valued (VV) convolution of Dalal and
Sandoval (direct, or by FFT with a documented crossover), and planar Fourier
transforms. The port is validated by replaying the NuGApy fixtures:

```csharp
VectorSignalsEuclideanValidations.ValidateAll("fixtures/signals.json");
```

## Running the validation suite

The project is a console application whose `Main` is the validation harness.
Open `Program.cs`, enable the evaluators you want (spaces, subspaces,
bivectors, similitudes — per family; geometry decoders; matrix functions;
robustness and rotor-pipeline tracers; the CGA implementation comparison),
then:

```bash
git clone https://github.com/ga-explorer/NuGA.NET.git
cd NuGA.NET
dotnet run
```

Each evaluator reports per-trial and aggregate accuracy against its
extended-precision reference; the fixtures for the signals validations live in
`fixtures/signals.json` (generated by NuGA-Rust's `tools/gen_signal_fixtures.py`).

## Documentation

- [`QuadraticSpaces/NuGA_Math_Guide.adoc`](QuadraticSpaces/NuGA_Math_Guide.adoc) —
  the mathematics: metric classification, isometry groups, blades, bivectors,
  similitudes, and every algorithm with its tolerance and cost (~1,700 lines).
- [`QuadraticSpaces/NuGA_API_Guide.adoc`](QuadraticSpaces/NuGA_API_Guide.adoc) —
  the system design and the public API of every class family, with worked
  examples (~2,800 lines).
- Per-folder READMEs in `GeometricAlgebra/`, `LinearAlgebra/`, and their
  subfolders (conventions, product tables, numerical notes).
- `QuadraticSpaces/Samples/` — 20 production-ready samples in three size
  regimes: small (2D/3D spatial mechanics and graphics), medium (10D–50D
  signal processing and machine learning), large (100D+ data science).
- `QuadraticSpaces/Spaces/WittSpace_Guide.md` and
  `QuadraticSpaces/Converters/WittMetricConverter.md` — design notes for the
  Witt layout and its converter.

## The NuGA family

| Library | Language | Role |
|---|---|---|
| [NuGA.NET](https://github.com/ga-explorer/NuGA.NET) | C# (this repo) | The original `QuadraticSpaces` implementation; reference for the ports. |
| [NuGApy](https://github.com/ga-explorer/NuGApy) | Python (NumPy + SciPy) | Faithful port of the C# `QuadraticSpaces` library; reference implementation of `nuga.signals`. |

The ports are kept in lock-step: NuGApy's class families are validated by
Python ports of the C# accuracy evaluators, and the C# signals layer replays
NuGApy's fixtures to rounding. NuGA-Rust (in development) generates the shared
fixture files.

## Status

Active development. Modern C# throughout — primary constructors, required and
init members, record structs, field-backed property accessors — with nullable
reference types enabled. Requires the .NET 10 SDK.

## License

MIT — see [LICENSE](LICENSE). Copyright (c) 2026 Ahmad Hosny Eid.
