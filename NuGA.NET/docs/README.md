# NuGA.NET

**Numerical geometric algebra for C# — over real quadratic spaces of *any* signature.**

![.NET 10](https://img.shields.io/badge/.NET-10-512BD4)
![C# 14](https://img.shields.io/badge/C%23-14-68217A)
![MathNet.Numerics](https://img.shields.io/badge/built%20on-MathNet.Numerics-9C27B0)
![License](https://img.shields.io/badge/license-MIT-green)
![Last commit](https://img.shields.io/github/last-commit/ga-explorer/NuGA.NET)
![Repo size](https://img.shields.io/github/repo-size/ga-explorer/NuGA.NET)

NuGA.NET is a C# library for numerical geometric algebra over real quadratic spaces: Euclidean and
anti-Euclidean, but also Lorentzian, Galilean and fully degenerate metrics. It computes with
**subspaces (blades)**, **bivectors** and **similitudes (scaled versors)** by means of numerical
linear algebra: every blade is a weighted orthonormal frame, every bivector is a skew-symmetric
coefficient matrix, and every transformation is a product of reflections.

On top of the quadratic spaces it has projective geometric algebra (PGA), conformal geometric
algebra (CGA) in two coordinate layouts, and affine subspaces. It also has full multivectors in any
metric, quaternions and dual quaternions, operators that commute with a symmetry group,
vector-valued signals, exact derivatives of functions of all these objects, fits of objects and
motions to data, and square-root Kalman filters.

NuGA.NET is the original implementation of NuGA. It grew out of the `QuadraticSpaces` part of
[GeometricAlgebraFulcrumLib](https://github.com/ga-explorer/GeometricAlgebraFulcrumLib), and is now
developed together with its Python port [NuGApy](https://github.com/ga-explorer/NuGApy).

This is version **0.15.0**. NuGA.NET is one of five libraries with the same capabilities, in C#,
Python, Julia, MATLAB and Rust/TypeScript: see [The NuGA family](#the-nuga-family).

**Contents:** [The NuGA family](#the-nuga-family) · [What's new](#whats-new-in-v0150) · [Why NuGA.NET?](#why-nuganet) · [Space families](#the-space-families) · [Library map](#library-map) · [Installation](#installation) · [Quick start](#quick-start) · [Numerics](#numerics) · [Geometry](#geometry-on-top-pga-cga-and-affine-subspaces) · [Multivectors, symmetry, rigid motions](#full-multivectors-symmetry-operators-and-rigid-motions) · [Calculus and estimation](#geometric-calculus-and-estimation) · [Kalman filters](#kalman-filters) · [Symmetric systems and signals](#symmetric-systems-and-signals) · [Working in C#](#working-in-c) · [Conventions](#conventions) · [Tests and validations](#tests-and-validations) · [Documentation](#documentation) · [Repository layout](#repository-layout) · [Background](#background-and-related-work) · [Citation](#citation) · [License](#license)

## The NuGA family

NuGA exists for five programming environments. Choose the repository for your language:

| Library | Language | Role |
|---|---|---|
| [NuGA.NET](https://github.com/ga-explorer/NuGA.NET) **(this repository)** | C# (.NET 10) | The original implementation. It also has extended-precision scalars, sample programs, and walkthroughs of the operator theory. |
| [NuGApy](https://github.com/ga-explorer/NuGApy) (`nuga`) | Python (NumPy and SciPy) | The Python port of NuGA.NET, now developed together with it, and the reference for the three versions below. It also has a tutorial notebook. |
| [NuGA.jl](https://github.com/ga-explorer/NuGA.jl) | Julia (no dependencies) | The Julia version, with multiple dispatch and operators such as `a ∧ b`. |
| [NuGA-MATLAB](https://github.com/ga-explorer/NuGA-MATLAB) (`+nuga`) | MATLAB (no toolboxes) | The MATLAB version, with objects that hold many items at once, and tutorial scripts. |
| [NuGA-Rust](https://github.com/ga-explorer/NuGA-Rust) (`nuga`, `@nuga/core`) | Rust, WebAssembly and TypeScript | The version for native programs, browsers and Node.js, with an interactive website. |

The five libraries have the same version number, the same capabilities and similar names, and the
examples on this page give the same numbers in each of them. NuGA.NET computes a file of reference
values, and NuGApy records test cases for random inputs. The tests of the other libraries read both.

## What's new in v0.15.0

- **Integrals.** `XGaFloat64IntegrationDomain` is an oriented curve, surface or solid, from a formula or from a
  mesh of flat pieces. It integrates numbers, multivectors and forms, and `IntegrateAdaptive` also
  gives an error estimate. `GetMoments` has the mass, the centroid and the inertia. The `GetCone` of a
  closed surface is the solid inside, so the triangles of a surface are enough. See
  [Integrals and differential forms](#integrals-and-differential-forms).
- **Alternating forms.** `XGaFloat64AlternatingForm` holds linear forms and forms of higher degree, with
  the wedge product, the pullback and the Hodge dual. The values and the pullback also work in PGA.
- **Differential forms.** `XGaFloat64DifferentialForm` has an exact `ExteriorDerivative`, the
  Laplacian, the pullback along a map, integrals with the sign of Stokes' theorem, and the
  `GetPotential` of a closed form.
- **Derivatives of derivatives.** The operators of the calculus can be nested, as in
  `Curl(y => Curl(f, y, n), x, n)`.

Version 0.14.0 introduced [bilinear forms](#bilinear-forms), the solution of equations, means and the
uncertainty of [linear maps](#linear-maps-between-spaces).

## Why NuGA.NET?

- **Arbitrary signature, degeneracy included.** Work in the metric your problem actually lives in:
  Euclidean `R^n`, Minkowski `R^{3,1}`, the degenerate Galilean metric of PGA, or any symmetric,
  possibly singular metric matrix `M`. Null directions and semi-Euclidean signatures are regular
  cases, not error cases.
- **Numerics first.** Every algorithm carries its numerical tolerance. The accuracy-critical kernels
  (dot products, sums, norms, determinants) are compensated, small angles do not cancel, and
  determinants do not overflow.
- **Factored and full representations.** Blades and versors are stored in factored form, so the
  storage grows with `n²` and hundreds of dimensions are possible. When you need sums of different
  grades, there are sparse full multivectors in the same metric and the same coordinates, with
  conversions both ways.
- **Two coordinate layouts for CGA.** Conformal geometry works both in the canonical layout
  (`e_1..e_n, e_+, e_-`) and in the Witt layout (`e_o, -e_inf, e_1..e_n`), with validated
  conversions between them.
- **Derivatives included.** Functions of multivectors, blades, bivectors and similitudes are
  differentiated with exact rules, not with finite differences.
- **Uncertainty included.** The state of a Kalman filter can be a vector, a motor, an extended pose,
  a subspace, a circle or a sphere, with square-root covariances and smoothers.
- **Checked against the other libraries.** NuGA.NET computes the reference values that the tests of
  the other four libraries read, and its own tests replay them.
- **Extended precision built in.** `Float128` and `Float256` software scalar types (with complex and
  dual-number variants) are the references of the accuracy evaluators, and your own code can use
  them too.
- **Validated, not just tested.** Accuracy evaluators run every class family on random objects in
  many dimensions: spaces, subspaces, bivectors, similitudes, converters, geometry and signals.
- **Modern C#.** Primary constructors, required and init members, record structs and field-backed
  properties, with nullable reference types enabled.

## The space families

Five families cover every real quadratic space, each with its space, subspace (blade), bivector and
similitude class:

| Family | Metric | Space class |
|---|---|---|
| Grassmann | identity; the Euclidean engine behind the rest | `GrassmannSpace` |
| Euclidean | identity | `EuclideanQuadraticSpace` |
| Canonical | diagonal η ∈ {−1, 0, +1}ⁿ (degenerate allowed) | `CanonicalQuadraticSpace` |
| Sylvester | general symmetric M = Q·diag(s⊙η)·Qᵀ, also singular | `SylvesterQuadraticSpace` |
| Witt | signature (p, q) as null pairs and a definite tail | `WittQuadraticSpace` |

The Grassmann family is the Euclidean engine behind the rest: every quadratic space has a Grassmann
space of the same dimension and tolerances, and leaves its Euclidean geometry to it. The companion
classes follow one naming pattern: `WittSubspace`, `WittBivector`, `WittSimilitude`, and so on.

## Library map

One project (`net10.0`) with these namespaces, all under `NuGA.NET`:

| Part | Namespace |
|---|---|
| Spaces, blades, bivectors and similitudes of the five families | `QuadraticSpaces.Spaces`, `.Subspaces`, `.Bivectors`, `.Similitudes` |
| Converters between metrics and coordinate layouts | `QuadraticSpaces.Converters` |
| Linear maps between two spaces | `QuadraticSpaces.Outermorphisms` |
| Bilinear forms: inertias, stiffnesses, weights | `QuadraticSpaces.Forms` |
| Alternating and differential forms, and integrals over curves, surfaces, solids and meshes | `GeometricAlgebra.Forms`, `GeometricAlgebra.Calculus.Integration` |
| PGA, CGA, affine subspaces, cameras | `QuadraticSpaces.Geometry` |
| Sparse full multivectors in any metric, rotors, versors, outermorphisms, frames | `GeometricAlgebra` (the `XGa` classes: sparse multivectors over an unbounded basis, with Euclidean, projective, conformal or any other `Cl(p, q, r)` metric) |
| Quaternions, dual quaternions, and linear maps stored by planes and directions | `LinearAlgebra` (also vectors in 2D, 3D, 4D and N-D, angles, frames) |
| Geometric calculus | `GeometricAlgebra.Calculus`, `QuadraticSpaces.Calculus`, `QuadraticSpaces.Geometry.Calculus` |
| Fits of objects and motions, least squares for versors | `QuadraticSpaces.Estimation` |
| Kalman filters, smoothers, steady states, consistency tests | `QuadraticSpaces.Filtering`, `SymmetryOperators.Filtering` |
| Operators that commute with a symmetry group, their transforms, polarization, steered convolutions, passivity and stability | `SymmetryOperators` |
| Batched scale-rotations, vector-valued convolution and planar Fourier transforms | `QuadraticSpaces.Signals` |
| Validations | `QuadraticSpaces.Validations`, `GeometricAlgebra.Validations`, `LinearAlgebra.Validations` |
| Dense matrix utilities: real Schur decomposition, matrix functions, `MatrixExp`, orthogonal factorisations, skew-symmetric tridiagonal reduction | `Matrices` |
| `Float128` and `Float256` software scalars, complex and dual-number variants, `Float64Scalar` | `Scalars` |
| `IndexSet` (basis-blade ids), bit manipulation, permutations, statistics, text utilities | `Structures` |
| Sample programs | `QuadraticSpaces.Samples` |

## Installation

NuGA.NET needs the [.NET 10 SDK](https://dotnet.microsoft.com/download).

```bash
git clone https://github.com/ga-explorer/NuGA.NET.git
cd NuGA.NET
dotnet build
```

To use the library, add a reference to the project from your own project, which also needs
`net10.0`:

```bash
dotnet add reference path/to/NuGA.NET/NuGA.NET/NuGA.NET.csproj
```

The project is a console application, so it can also run its walkthroughs and evaluators: see
[Tests and validations](#tests-and-validations).

## Quick start

The examples of this page form one program: each one uses the objects of the examples before it. A
line with `// →` shows an expression and its value; to print it, write it in
`Console.WriteLine(...)`.

### Blades, bivectors and rotors

A plane in space and its products, then a Minkowski space, a bivector exponential, and back again:

```csharp
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Converters;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.SymmetryOperators.Filtering;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Passivity;
using NuGA.NET.SymmetryOperators.Symmetry;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

static RealVector V(params double[] x) => DenseVector.OfArray(x);

var e3 = EuclideanQuadraticSpace.Euclidean(3);
var plane = e3.Subspace([V(1, 0, 0), V(1, 1, 0)]);                      // the span of two vectors
var volume = plane.GaOp(e3.Vector(V(0, 0, 2)));                         // outer product
volume.Weight;                                                          // → 2
plane.ProjectVector(V(1, 2, 3));                                        // → (1, 2, 0)

var space = WittQuadraticSpace.Minkowski(4);                            // signature (3, 1): one null pair + 2 tail axes
var b = space.BivectorFromOuterProduct(V(1, 2, 0.5, -1), V(0, 1, 1, 2)) * 0.2;
var rotor = b.Exp();                                                    // a similitude (scaled versor)
space.IsMetricIsometry(rotor.GetIsometryMatrix());                      // → true
rotor.MapVector(V(1, 0, 0, 0));                                         // → (0.9747, -0.4994, -0.4614, -0.8721)
rotor.GetLogarithmBivector();                                           // principal logarithm, back to b
```

### Conformal geometry

Encode a sphere in the Witt layout, move it, and decode it. The canonical layout has the same
methods:

```csharp
var cga = WittCGaGeometricSpace.Create(3);                              // or CanonicalCGaGeometricSpace.Create(3)
var ball = cga.IpnsHyperSphere(V(1, 2, 0), 4);                          // centre (1, 2, 0), squared radius 4
cga.IpnsRoundContainsPoint(ball, V(3, 2, 0));                           // → true
var moved = cga.Translation(V(0, 0, 5)).MapSubspace(ball);
cga.DecodeIpnsBlade(moved).Center;                                      // → (1, 2, 5)
```

## Numerics

- **Tolerances.** `NumericalTolerances` is a set of five tolerances: zero, geometric, equivalence,
  rank and convergence. Every space owns one, and you can choose it when you create the space. Each
  one is stored as a base value and seen by callers as base·√n, which models the growth of
  accumulated rounding errors, so one calibration holds at every dimension. Use
  `NumericalTolerances.FromDimensions(n, ε)`, or a factory of a space that takes a single tolerance.
- **Compensated kernels.** Dot products and sums carry their rounding errors along (error-free
  transforms), and determinants are stored as a sign and a logarithm.
- **Exponentials and logarithms.** The exponential of a bivector is the matrix exponential of
  `L = C·M`, with structured kernels for diagonal and Witt metrics. The principal logarithm is its
  inverse, in every metric family, degenerate ones included.
- **Few reflections.** The similitude of an isometry matrix has the smallest possible number of
  reflections.
- **Extended-precision references.** `Float128` and `Float256` in the `Scalars` layer are the
  references of the accuracy evaluators.
- **Spectral machinery.** A real Schur decomposition and `RealSchurMatrixFunctions` serve the
  isometry logarithms, the reflection factorisations with clustered eigenvalues, and the sparse
  skew-symmetric Schur reduction of the plane decompositions.

## Geometry on top: PGA, CGA, and affine subspaces

- **Affine subspaces**: points, lines, planes and their kin, with distances and containment
  (`AffineSubspace`).
- **PGA** over the Galilean metric (`PGaGeometricSpace`): points, lines and planes, reflections and
  motors. The last basis vector `e_0` is the null direction, with `e_0² = 0`.
- **CGA** in the canonical and the Witt layout (`CanonicalCGaGeometricSpace` and
  `WittCGaGeometricSpace`, with the shared classification `CGaBladeKind` and `CGaBladeEncoding`):
  encoders for directions, flats, tangents and rounds (OPNS and IPNS), classification and decoding,
  containment and distances, and the full conformal versor set: translations, rotations, scalings,
  inversions, reflections and loxodromic maps.
- **Converters** (`SymmetricToDiagonalConverter`, `SymmetricToInertiaConverter`,
  `SymmetricToEuclideanConverter`, `BilinearSpaceConverter`, `WittMetricConverter`) turn a
  computation in one metric into a computation in another: symmetric to diagonal, inertia or
  Euclidean coordinates, bilinear spaces, and Witt to canonical coordinates.

### Linear maps between spaces

An outermorphism extends a linear map to blades by `f(a ∧ b) = f(a) ∧ f(b)`. Use it for maps between two
spaces, and for maps that are not similitudes, such as projections and stretches.

```csharp
var spacetime = CanonicalQuadraticSpace.FromSignature(3, 1, 0);
var output = EuclideanQuadraticSpace.Euclidean(3);
var f = Outermorphism.FromMatrix(spacetime, output, DenseMatrix.OfArray(new double[,] { { 1, 0, 0, 1 }, { 0, 2, 0, 0 }, { 0, 0, 1, 1 } }));
f.MapVector(V(1, 2, 3, 4));                                             // → (5, 4, 7)
f.MapSubspace(spacetime.Vector(1, 0, 0, 0).GaOp(spacetime.Vector(0, 1, 1, 0)));   // the image of a plane, a EuclideanSubspace
f.Kernel();                                                             // the line of (1, 0, 1, -1)
f.Adjoint();                                                            // f(x)·y = x·f̄(y) for the metrics of both spaces

var mirror = Outermorphism.HyperplaneReflection(spacetime, V(1, 1, 0, 0));
mirror.Determinant();                                                   // → -1
```

A map has the decompositions of its matrix, for the metrics of its spaces, and tests for its kind:

```csharp
var sheet = EuclideanQuadraticSpace.Euclidean(2);
var g = Outermorphism.FromMatrix(sheet, DenseMatrix.OfArray(new double[,] { { 1.2, 0.5 }, { 0, 0.9 } }));     // the deformation of a sheet
var stretches = g.SingularValueDecomposition().SingularValues;          // → 1.3709 and 0.7878
g.Determinant();                                                        // → 1.08
var (_, isometry, stretch) = g.PolarDecomposition();                    // first the stretch, then the isometry
var turn = isometry.ToSimilitude();                                     // a rotation by 13.39 degrees
(g.IsAutomorphism(), g.IsSimilitude(), isometry.IsRotation());          // → (true, false, true)
var halfway = g.Log().Exp(0.5);                                         // the state after half of the time
```

For PGA, `AffineMap`, `Homography` and `PinholeCamera` create maps of points, lines and planes:

```csharp
var pga = PGaGeometricSpace.Create(3);
var camera = pga.PinholeCamera(DenseMatrix.OfArray(new double[,] { { 800, 0, 320 }, { 0, 800, 240 }, { 0, 0, 1 } }));
camera.MapPoint(V(1, 0.5, 4));                                          // → (520, 340)
var line = camera.MapFlat(pga.Line(V(1, 0.5, 4), V(0, 1, 1)));          // the image of a line
camera.PullBackFlat(line);                                              // the plane through the camera and the line
```

Maps can be found from measured data. Here a camera is found from the corners and the face centres of a
cube, seen with whole pixels (simulated data). One corner has a wrong match, which the robust loss
almost ignores:

```csharp
var original = pga.PinholeCamera(DenseMatrix.OfArray(new double[,] { { 800, 0, 320 }, { 0, 800, 240 }, { 0, 0, 1 } }), translation: V(0.1, -0.2, 6));
double[] signs = [-1, 1];
RealVector[] cube =
[
    .. from x1 in signs from x2 in signs from x3 in signs select V(x1, x2, x3),
    .. from sign in signs from axis in Enumerable.Range(0, 3) select DenseVector.Create(3, i => i == axis ? sign : 0)
];
var pixels = cube.Select(p => original.MapPoint(p).PointwiseRound()).ToArray();
pixels[3] += V(40, -25);                                                // a wrong match

var found = new ProjectiveMapFit(pga, PGaGeometricSpace.Create(2), options: new MapFitOptions(Loss: new StudentTLoss())).Fit(cube, pixels);
var (k, rotation, translation) = found.Map.GetCameraParameters();       // focal length 801.1 pixels, translation (0.111, -0.190, 6.004)
var weight = found.Weights[3];                                          // → 0.00025
```

- In a space with an indefinite metric, some maps have no singular value decomposition or no polar
  decomposition. These methods then give an error. The metric of PGA is degenerate, so for an affine map
  use its linear part.
- Not every map has a real logarithm: a reflection has none.

The [README of the outermorphisms](NuGA.NET/QuadraticSpaces/Outermorphisms/README.md) has the complete
examples of the voltage-current bivector and of a camera pose from points and lines.

### Bilinear forms

A bilinear form is a number `b(x, y)` that is linear in two vectors. Here the masses and the
stiffnesses of a building with three floors are two forms, and their common axes are the modes of its
vibration. The numbers are only an example, in tonnes and MN/m.

```csharp
using NuGA.NET.QuadraticSpaces.Forms;

var floors = EuclideanQuadraticSpace.Euclidean(3);
var mass = BilinearForm.FromMatrix(floors, DenseMatrix.OfDiagonalArray([20, 20, 15]));
var stiffness = BilinearForm.FromMatrix(floors, DenseMatrix.OfArray(new double[,] { { 40, -20, 0 }, { -20, 35, -15 }, { 0, -15, 15 } }));
stiffness.EvaluateQuadratic(DenseVector.OfArray([0.01, 0.02, 0.03]));    // → 0.0055, twice the energy in MJ
var modes = stiffness.GetPrincipalAxes(mass);                            // K v = λ M v
modes.Values.Select(v => Math.Sqrt(1000 * v) / (2 * Math.PI));           // → 2.375, 6.099, 8.802 Hz

// Correlations that were measured one by one do not belong together. The nearest covariance matrix:
var measured = BilinearForm.FromMatrix(floors, DenseMatrix.OfArray(new double[,] { { 1, 0.9, 0.2 }, { 0.9, 1, 0.9 }, { 0.2, 0.9, 1 } }));
var signature = measured.Signature;                                      // → (2, 1, 0)
measured.NearestPositive().GetMatrix().Row(0);                           // → 1.0407, 0.8377, 0.2407
```

- The values of a form do not depend on the metric, so it works in every space, including the one of PGA.
  The principal axes need a positive definite metric or second form.
- A bivector is a skew form. A symmetric form has no blade, which is why it has its own class.

## Full multivectors, symmetry operators, and rigid motions

Multivectors hold only their nonzero terms, in any metric, with rotors, versors, outermorphisms and
frames. The symmetry operators project a matrix on the class that commutes with a group and measure
the distance from it. Quaternions and dual quaternions describe rotations and rigid motions.

```csharp
var ga = XGaFloat64Processor.Euclidean;
ga.Vector(1, 2, 0).Gp(ga.Vector(0, 1, 3));                              // → 2 + e12 + 3 e13 + 6 e23

var end = LinFloat64DualQuaternion.TranslationRotation(
    LinFloat64Vector3D.Create(0, 0, 2), LinFloat64Vector3D.Create(0, 0, 1), LinFloat64TurnAngle.FromRadians(Math.PI / 2));
var half = LinFloat64DualQuaternion.Identity.ScLerp(end, 0.5);          // half of the screw motion
half.TransformPoint(LinFloat64Vector3D.Create(1, 0, 0));                // → (0.7071, 0.7071, 1)

var z = DenseMatrix.OfArray(new[,] { { 2, 0.5, 0.4 }, { 0.4, 2, 0.5 }, { 0.5, 0.4, 2.2 } });
EquivariantProjection.Rho(z, SymmetryGroups.CyclicChannelShift(3));     // distance from the balanced operators, → 0.0435
```

## Geometric calculus and estimation

You write a function with the usual methods, and the library differentiates it. The first
derivatives are exact up to rounding, and there is no step size to choose.

| Task | Where |
|---|---|
| Differential, gradient, divergence, curl, Laplacian, adjoint and Jacobian matrix of functions of multivectors, to any order | `XGaFloat64Calculus`, `XGaFloat64MultivectorJet`, `Float64ScalarJet` |
| Derivatives of functions of vectors, bivectors, blades and similitudes, in all five families; shortest paths between subspaces and parallel transport | `e3.GetCalculus()` (`QuadraticSpaceCalculus`) |
| Curved surfaces: covariant derivatives, shape operator, curvature | `XGaFloat64VectorManifold` |
| Rates of points, lines, planes, circles, spheres and motions in PGA and CGA, and velocities of moving bodies | the methods of the PGA and CGA spaces accept arguments with rates; `DecodeMotion`, `GetVelocity`, `RigidVelocity` |
| Integrals over curves, surfaces, solids and meshes; alternating and differential forms | `XGaFloat64IntegrationDomain`, `XGaFloat64DifferentialForm` |
| Fits of flats, circles and spheres | `FittedObjects` |
| Fits of motors, similarities and conformal maps | `TransformationFit`, `LeastSquares` |
| Fits of linear maps, affine maps, homographies and cameras, from points and lines | `ProjectiveMapFit`, `OutermorphismFit` |

```csharp
XGaFloat64Calculus.Gradient(y => y.Norm(), ga.Vector(1, 2, 2), 3);      // x / |x|, → (1/3, 2/3, 2/3)

// The velocity of a rotated point: the derivative by a bivector
var spin = e3.BivectorFromOuterProduct(V(1, 0, 0), V(0, 0, 1));
e3.GetCalculus().Differential(x => x.Exp().MapVector(V(1, 2, 3)), spin * 0.5, spin);     // → (2.1533, 0, -2.3159)

// The rigid motion that fits measured points best
RealVector[] points = [V(0, 0, 0), V(1, 0, 0), V(0, 2, 0), V(0, 0, 3)];
RealVector[] measured = [V(1, 0, 0), V(1, 1, 0.01), V(-1, 0, 0), V(1, 0, 3)];
var fit = TransformationFit.Create(pga).FitPoints(points, measured);
pga.DecodeMotion(fit.Transformation).Translation;                       // → (1.0005, 0.0011, 0.0025)
```

### Integrals and differential forms

An integration domain is an oriented curve, surface or solid. A differential form is a function that
such a domain can integrate: a force along a path, a flux through a surface, or a density in a solid.
The numbers of these examples are not measured.

```csharp
using NuGA.NET.GeometricAlgebra.Calculus.Integration;
using NuGA.NET.GeometricAlgebra.Forms;
using static System.Math;

XGaFloat64Vector[] e = [ga.Vector(1, 0, 0), ga.Vector(0, 1, 0), ga.Vector(0, 0, 1)];
var origin = ga.VectorZero;
// Faraday's law for a ring of 10 cm, in a magnetic field along its axis that falls by 50π T/s
var electric = XGaFloat64DifferentialForm.FromComponents(ga, 3, 1, ([0], x => x[1] * (-25 * PI)), ([1], x => x[0] * (25 * PI)));
var disk = XGaFloat64IntegrationDomain.FromParametrization(ga, 3,
    u => XGaFloat64MultivectorJet.FromScalar(e[0], u[0] * u[1].Cos()) + XGaFloat64MultivectorJet.FromScalar(e[1], u[0] * u[1].Sin()),
    [(0, 0.1), (0, 2 * PI)], [false, true]);
electric.Integrate(disk.GetBoundary()!);                                // → 4.9348 V along the ring
electric.ExteriorDerivative().Integrate(disk);                          // → 4.9348, the same through the disk

// The area that a three-phase voltage sweeps in one period. A drop in phase 2 tilts its plane.
var period = XGaFloat64IntegrationDomain.Curve(ga, 3,
    t => XGaFloat64MultivectorJet.FromScalar(e[0], 325 * t.Cos()) + XGaFloat64MultivectorJet.FromScalar(e[1], 260 * (t - 2 * PI / 3).Cos())
        + XGaFloat64MultivectorJet.FromScalar(e[2], 325 * (t + 2 * PI / 3).Cos()), 0, 2 * PI, true);
period.GetCone(origin).GetDirectedMeasure();                            // → 229899 e01 - 287374 e02 + 229899 e12

// Mass and inertia of a steel body from the triangles of its surface
var surface = XGaFloat64IntegrationDomain.Mesh(ga,
    [[0, 0, 0], [0.3, 0, 0], [0, 0.3, 0], [0, 0, 0.3]], [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]);
var body = surface.GetCone(origin).GetMoments(_ => 7850, isSigned: true);
var mass = body.Mass;                                                   // → 35.325 kg
body.GetInertia().GetMatrix().Row(0);                                   // → 0.2384, 0.0397, 0.0397 kg m²
```

- A fixed order has no error estimate. Use the adaptive integrals for functions with peaks or corners.
- The test for a closed form looks at some points and is not a proof.
- The number of components grows as 2ⁿ, so the forms are for small dimensions.

## Kalman filters

The filters estimate moving objects from measurements with errors. The uncertainty of a motor is a
covariance of bivectors, so every estimate is again a motor. Covariances are stored as square roots.

| State | Use |
|---|---|
| Vector with linear functions; exact measurements and an unknown start are allowed | `LinearKalmanFilter` |
| Rotation, rigid motion or similarity, from points, directions, lines, planes, spheres, poses, or images of points and lines | `MotorFilter` |
| Rotation, velocity, position, landmarks and sensor errors of a body with an inertial sensor | `InertialFilter` |
| Subspace that turns | `SubspaceMotionFilter` |
| Circle or sphere | `RoundFilter` |
| Large linear system with a symmetry | `SymmetricKalmanFilter` |
| Sequences, harmonics and frequency of a polyphase signal | `PolyphaseTracker` |
| System that is constant in a turning frame, such as a salient machine | `RotatingFrameFilter` |
| Your own state and functions | `KalmanFilter` |

```csharp
var poses = MotorStates.Create(pga);
var start = poses.CreateGaussian(poses.Exp(V(0, 0, 0, 0, 0, 0)), poses.GetCovariance(1, 0.7));   // deviations: length 1, angles 0.7
var filter = MotorFilter.Create(start, gate: 0.999);                    // outliers are ignored

RealVector[] marks = [V(4, 0, 0), V(0, 5, 0), V(0, 0, 3), V(-3, 2, 1)];                          // known points of the world
var small = Covariance.FromVariance(3, 0.01);
filter.Update(filter.Measurements.Points(marks, [.. marks.Select(m => m - V(1, 0, 0))], small)); // where the body sees them
var turning = DenseMatrix.OfArray(new[,] { { 0, -0.3, 0 }, { 0.3, 0, 0 }, { 0, 0, 0 } });
filter.PredictVelocity(new RigidVelocity(V(0.5, 0, 0), turning), 1, poses.GetCovariance(0.02, 0.02));
filter.Update(filter.Measurements.Points([marks[0]], [V(2.4, -0.8, 0)], small)).IsAccepted;      // → true
poses.Decode(filter.Mean).Translation;                                  // → (1.4829, 0.0694, 0.0002)
filter.Smooth();                                                        // the path, given all measurements
```

`FilterStep` computes the steady state of a linear filter, and `Consistency.Simulate` tests whether
the errors of a filter have the covariance that it estimates.

### Wrong measurements and unknown noise

New in 0.11.0. Two sensors measure the same constant value 5, and one of the 16 values is wrong. The
robust loss gives it a small weight, and the noise estimate takes the place of a noise covariance
that you do not know:

```csharp
var values = DenseMatrix.OfArray(new[,] { { 5.1, 4.9 }, { 5.0, 5.1 }, { 4.9, 5.0 }, { 5.1, 9.0 }, { 5.0, 4.9 }, { 4.9, 5.1 }, { 5.1, 5.0 }, { 5.0, 4.9 } });
var both = DenseMatrix.OfArray(new double[,] { { 1 }, { 1 } });         // both sensors show the state

LinearKalmanFilter Run(NoiseEstimate noise)
{
    var f = new LinearKalmanFilter(V(0), Covariance.UnknownIn(1));
    foreach (var row in values.EnumerateRows())
        f.Update(row, both, noise, loss: new StudentTLoss(), groupSize: 1);     // each sensor has its own weight
    return f;
}

var noise = new NoiseEstimate(DenseMatrix.CreateIdentity(2), NoiseStructure.Scale);      // first guess: variance 1
NoiseFit.Find(() => Run(noise), [noise]);                               // the most likely noise for recorded data
Math.Sqrt(noise.Matrix[0, 0]);                                          // → 0.1012
Run(noise).Mean;                                                        // → 5.0029, not 5.25
```

- With Student's t distribution, the noise is the scale matrix of the errors, not their covariance.
  Huber's loss has only one best state for a linear model.
- A first guess of the noise that is much too small needs many measurements to grow. Start with a
  value that is too large.
- `SymmetricKalmanFilter` and `RotatingFrameFilter` still need a noise that is known.

## Symmetric systems and signals

If a system does not change when its channels change places, its filters, covariances and stability
tests split into small independent parts, the modes of the symmetry group.

| Task | Use |
|---|---|
| Modes of any group, with type and multiplicity | `ModeDecomposition` |
| Filter and steady state with one small problem for each mode | `SymmetricKalmanFilter`, `SymmetricFiltering.GetSteadyState` |
| Does a covariance have a symmetry? A better estimate from few samples | `CovarianceSymmetry.GetShares`, `.Test`, `.Estimate` |
| Axes, plane and direction of an ellipse with errors | `UncertainEllipse` |
| Wiener filters, and the frequency response of a Kalman filter | `WienerFilter`, `SteadyResponse` |
| Passivity and the safe unbalance, without a grid of frequencies | `StateSpaceModel`, `StabilityMargin` |
| Errors of a pose that the symmetry of the markers makes independent | `PoseSymmetry` |
| Best linear part of a function, with its distortion | `GetBestLinearPart` of `Gaussian` |

Phase a of a three-phase supply falls to 40% at 0.1 s:

```csharp
var volts = DenseMatrix.Create(400, 3, (k, p) =>
    (p == 0 && k >= 200 ? 0.4 : 1) * Math.Cos(2 * Math.PI * (50 * k / 2000.0 - p / 3.0)));
var tracker = new PolyphaseTracker(new PolyphaseModel(2000, [50], Covariance.FromVariance(3, 0.0025), 1));
tracker.Track(volts);                                                   // after each sample
tracker.Smooth()[300].Amplitudes;                                       // zero, negative, positive sequence: → 0.2, 0.2, 0.8

new StabilityMargin(DenseMatrix.OfArray(new double[,] { { -1, 20 }, { 0, -1 } })).Margin;   // → 0.0499, but the eigenvalues are at -1
```

**Vector-valued signals.** `QuadraticSpaces/Signals` has batched polar scale-rotations
`|x| X^{-1/2} v X^{1/2}`, the vector-valued (VV) convolution of Dalal and Sandoval (direct, or by
FFT for long signals), and planar Fourier transforms. It was written first in NuGApy and then ported
to C#.

## Working in C#

**Any symmetric metric.** Blades over a general metric, with a conversion to diagonal coordinates:

```csharp
// SylvesterQuadraticSpace.Sylvester(metricMatrix) takes any symmetric matrix; .Diagonal(...) takes its diagonal.
var sylvester = SylvesterQuadraticSpace.Diagonal([1.0, 1.0, 1.0, 0.0]);         // Galilean: the last direction is null
var blade = sylvester.Subspace([V(1, 0, 0, 1), V(0, 1, 1, 0)]);                 // orthonormalised on construction

var converter = new SymmetricToDiagonalConverter(sylvester);
var diagonal = converter.ToDiagonal(blade);                                     // a CanonicalSubspace
```

**Samples.** [`QuadraticSpaces/Samples/`](NuGA.NET/QuadraticSpaces/Samples) has sample programs for
each kind of metric in three sizes: small (2D to 4D, mechanics and graphics), medium (signal
processing and machine learning) and large (100D and more, data science).

**Walkthroughs.**
[`SymmetryOperators/Walkthroughs/`](NuGA.NET/SymmetryOperators/Walkthroughs/README.md) is a guided
tour of the operator theory behind `SymmetryOperators`, with the mathematics, the library calls and
the numbers that they print.

## Conventions

| | NuGA.NET |
|---|---|
| Indices in code | from 0 |
| Basis names in text | from 1: `<1, 2>` is e12 |
| Vectors | MathNet `Vector<double>`; a list of points is a list of vectors |
| Frames of blades, reflection normals | columns of a matrix |
| Signals | rows are time samples, columns are channels |
| Composition | `f * g` applies `g` first |
| Outer product of blades | `a.GaOp(b)` |

**Sign of quaternions.** The quaternion types store the rotation by θ about the unit axis n as
`(cos θ/2, −sin θ/2 · n)`, the components of the rotor. This is the conjugate of the convention of
most graphics libraries. `EuclideanRotationFromQuaternion3D` takes a `LinFloat64Quaternion`, so it
has the same convention. The real part of a dual quaternion motion has `+ sin θ/2 · n`, the usual
convention for rigid motions.

## Tests and validations

Run the unit tests, which include the reference values for all five libraries:

```bash
dotnet test NuGA.NET.Tests
```

`Main` in [`Program.cs`](NuGA.NET/Program.cs) starts the walkthroughs. All of them take a few
seconds, and numbers choose sections:

```bash
dotnet run --project NuGA.NET              # all walkthroughs
dotnet run --project NuGA.NET -- 9 12      # sections 9 and 12
```

`Main` is also the runner of the validation suite. Delete the two marked lines at its top, enable
the evaluators that you want (spaces, subspaces, bivectors and similitudes of each family, geometry
decoders, matrix functions, robustness and rotor-pipeline tracers, the comparison of the CGA
implementations), and run the project again. Each evaluator reports the accuracy of its trials
against an extended-precision reference.

The signals are validated with fixtures of NuGApy. Download
[`fixtures/signals.json`](https://github.com/ga-explorer/NuGA-Rust/blob/main/fixtures/signals.json)
from NuGA-Rust, whose `tools/gen_signal_fixtures.py` generates it, and pass its path:

```text
VectorSignalsEuclideanValidations.ValidateAll("fixtures/signals.json");
```

## Documentation

| Document | Contents |
|---|---|
| Math Guide ([AsciiDoc](NuGA.NET/QuadraticSpaces/NuGA_Math_Guide.adoc), [PDF](NuGA.NET/QuadraticSpaces/NuGA_Math_Guide.pdf)) | The mathematics: metric classification, isometry groups, blades, bivectors, similitudes, and every algorithm with its tolerance and cost |
| API Guide ([AsciiDoc](NuGA.NET/QuadraticSpaces/NuGA_API_Guide.adoc), [PDF](NuGA.NET/QuadraticSpaces/NuGA_API_Guide.pdf)) | The system design and the public API of every class family, with worked examples |
| READMEs of the parts | [GeometricAlgebra](NuGA.NET/GeometricAlgebra/README.md) and its [Calculus](NuGA.NET/GeometricAlgebra/Calculus/README.md), [LinearAlgebra](NuGA.NET/LinearAlgebra/README.md), [SymmetryOperators](NuGA.NET/SymmetryOperators/README.md), [calculus of the spaces](NuGA.NET/QuadraticSpaces/Calculus/README.md) and [of the geometry](NuGA.NET/QuadraticSpaces/Geometry/Calculus/README.md), [Estimation](NuGA.NET/QuadraticSpaces/Estimation/README.md), [Outermorphisms](NuGA.NET/QuadraticSpaces/Outermorphisms/README.md), [bilinear forms](NuGA.NET/QuadraticSpaces/Forms/README.md), [Filtering](NuGA.NET/QuadraticSpaces/Filtering/README.md) |
| Validation notes | [GeometricAlgebra/Validations](NuGA.NET/GeometricAlgebra/Validations/README.md), [LinearAlgebra/Validations](NuGA.NET/LinearAlgebra/Validations/README.md) |
| Design notes | [Witt layout](NuGA.NET/QuadraticSpaces/Spaces/WittSpace_Guide.md), [its converter](NuGA.NET/QuadraticSpaces/Converters/WittMetricConverter.md), [symmetry operators](NuGA.NET/SymmetryOperators/symmetry-operators-design.md) |

## Repository layout

```text
NuGA.NET/
├─ NuGA.NET/                 the library (a console project)
│  ├─ QuadraticSpaces/       spaces, subspaces, bivectors, similitudes, converters, geometry, calculus,
│  │                         estimation, filtering, signals, samples, validations, the two guides
│  ├─ GeometricAlgebra/      sparse full multivectors, their calculus, integrals and forms
│  ├─ SymmetryOperators/     operators that commute with a symmetry group, filters, walkthroughs
│  ├─ LinearAlgebra/         vectors, quaternions, dual quaternions, linear maps
│  ├─ Matrices/              Schur decomposition, matrix functions, factorisations
│  ├─ Scalars/               Float128, Float256, dual numbers, scalar jets
│  ├─ Structures/            index sets, permutations, statistics
│  └─ Program.cs             walkthroughs and validation runner
├─ NuGA.NET.Tests/           unit tests, with the shared reference values in CrossLanguage/
└─ NuGA.NET.slnx
```

## Background and related work

The approach is a development of Chapter 5 of Daniel Fontijne's 2007 PhD thesis *Efficient
Implementation of Geometric Algebra*
([pure.uva.nl](https://pure.uva.nl/ws/files/4375498/52687_fontijne.pdf)): the multiplicative,
factorised representation of blades and versors, with `O(n²)` storage and `O(n³)` operations. NuGA
extends it to arbitrary metrics, including degenerate ones, through the isometry group: bivector
exponentials and principal logarithms take the place of versor simplification.

### Comparison with related multiplicative implementations

Besides NuGA.NET and its ports, only two other roughly similar implementations exist:
[TbGAL](https://github.com/Prograf-UFF/TbGAL) and
[GeometricAlgebra.jl](https://github.com/velexi-research/GeometricAlgebra.jl). This section compares
all four.

#### At a glance

| | Fontijne Ch. 5 | TbGAL | GeometricAlgebra.jl | NuGA.NET |
|---|---|---|---|---|
| Origin | 2007 PhD thesis, ch. 5 | 2020, *Adv. Appl. Cliff. Algebras* ([DOI](https://doi.org/10.1007/s00006-020-1053-1)) | 2022, Velexi Research (v0.1.1) | 2026, v0.15.0 |
| Language | Java (Colt, a LAPACK port) | C++17 templates + optional Python front-end (Eigen) | Julia | C# (.NET 10, MathNet.Numerics) |
| License | research prototype | GPL-3.0 | Apache-2.0 | MIT |
| Metrics | products and duals in general metric `M`; versor simplification only in `R^{n,0}`, `R^{0,n}`, `R^{n−1,1}`, `R^{1,n−1}` | non-degenerate diagonal `(p, q)`; predefined Euclidean, projective, spacetime and conformal models | Euclidean only (no metric parameter exists in the package) | any symmetric `M`, possibly singular — five families, degenerate metrics included |
| Blades | scalar + orthonormal factor matrix | `FactoredMultivector`, outer-product factored | orthonormal basis + signed volume | orthonormal frame + weight |
| Versors | scalar + factor matrix + simplification admin | `FactoredMultivector`, geometric-product factored | none | similitude: scale + reflection-normal matrix |
| Geometry layer | conformal model (one layout) | Euclidean, projective, spacetime, conformal models | none | affine subspaces, PGA (degenerate Galilean), CGA (canonical and Witt layouts) |
| Numerics | LAPACK; error analysis left as future work | Eigen; one global tolerance | Julia `LinearAlgebra` | compensated, error-free kernels; per-algorithm tolerances and costs |
| High dimensions | tipping point over additive at ≈ 10-D | targets `n > 256` | no claim made | exponentials, logarithms and projections tested at `n = 256` |

#### The foundation: Fontijne, Chapter 5 (2007)

Chapter 5, *Implementation of Geometric Algebra on a Multiplicative Basis*, established the
multiplicative method. A blade is a scalar magnitude plus an `n × k` matrix whose columns form an
orthonormal factorization (in a Euclidean metric); a versor is a scalar plus a matrix of unit
factors, carrying extra administration (`O`, `W`, `M_F`) for simplification. On this basis the
chapter gave algorithms for the outer product, the join (via SVD) and the meet, the Euclidean and
general-metric duals, the metric products (the left contraction through its adjoint relation with
the outer product), blade-preserving addition, inverses, and outermorphisms; for the blade→versor
conversion (the eigendecomposition of the metric Gram matrix `Fᵀ M F`); for factor-by-factor versor
application through reflections; and — its hardest piece — the versor simplification algorithm
implementing the geometric product, of proven cost `O(n³)` for diagonal metrics and `O(n⁴)` in
general. The chapter proved the `O(n²)` storage and `O(n³)` time bounds that make the method scale,
located the tipping point over additive implementations at around 10-D, and shipped as the Java
prototype *Gallant*.

The chapter also left open problems, stated plainly in its closing sections. Versor simplification
works only in `R^{n,0}`, `R^{0,n}`, `R^{n−1,1}` and `R^{1,n−1}`; it fails in metrics such as
`R^{4,2}`, where a versor can need more than `n` factors (the chapter's Eq. 5.19 example).
Exponentials are limited to 2-blades with a scalar square, because arbitrary bivectors would require
versor addition, "nor do we expect that there is an efficient algorithm for doing so". And the
simplification algorithm was never given an error analysis.

NuGA.NET keeps the chapter's representation and cost discipline — blades are orthonormal frames with
weights, every algorithm carries its tolerance and its leading cost — but rebuilds the
transformation machinery around the isometry group and its Lie algebra instead of versor
factorization. A bivector is stored as its exactly skew-symmetric coefficient matrix `C` and acts
through the isometry generator `L = C·M`; its exponential is the matrix exponential (with structured
kernels for the diagonal and Witt metrics, and an overflow guard), and the principal logarithm is
the inverse map. This route works in every metric family, degenerate ones included, and closes the
two gaps the chapter could not: arbitrary bivectors are exponentiated, and their logarithms
recovered, without versor addition or simplification. Similitude composition remains simple factor
concatenation, with on-demand normalization and, in the identity component, the exp/log round trip
as the reduced form. The numerics the chapter left unanalyzed are compensated and error-free, and
are validated against extended-precision references (`Float128`, `Float256`).

#### The closest sibling: TbGAL (2020)

TbGAL (Eduardo Vera Sousa and Leandro A. F. Fernandes, *Advances in Applied Clifford Algebras*
30(2):75, 2020, [DOI](https://doi.org/10.1007/s00006-020-1053-1)) is the closest sibling: a C++17
template library with an optional Boost.Python front-end that unifies blades and versors in one
`FactoredMultivector` type — a scalar plus a factor matrix, tagged by the factoring product (outer
for blades, geometric for versors). It is the one implementation that carries the chapter's hardest
piece forward: its geometric product performs Fontijne-style versor simplification on the fly,
maintaining the `M_F = Fᵀ M F` administration and the reciprocal frame, and its blade→versor
conversion uses the same eigendecomposition of the metric Gram matrix (the chapter's Eq. 5.14
machinery). It targets `n > 256` with worst-case `1 + n²` coefficients per blade or versor and
`O(n³)` operations, is described in a published paper, and is benchmarked in the related
ga-benchmark project.

Relative to NuGA.NET its limits are: non-degenerate diagonal metrics only — arbitrary `(p, q)`
signatures plus predefined models, of which its "projective" model is `R^{d+1}` with a *non-null*
extra axis rather than the degenerate Galilean metric of PGA; no degenerate or general symmetric
`M`; no meet or join in its documented operation set; no bivector exponentials or logarithms;
general blade addition throws `NotSupportedError` (only scalar cases are handled); and the numerics
are standard Eigen routines under one global tolerance. Development stopped in 2022.

#### The Julia package: GeometricAlgebra.jl (2022)

GeometricAlgebra.jl (Velexi Research, v0.1.1, May 2022) is the only other
multiplicative-representation package and, by its own account, the only multiplicative, numerically
focused one in the Julia ecosystem. A `Blade` is an orthonormal basis plus a signed volume — Chapter
5's blade representation, restricted to the Euclidean metric: no metric parameter appears anywhere
in the package, so all contractions, duals and projections are Euclidean. It provides the wedge
product, the left contraction, duals with respect to a containing blade or the pseudoscalar,
project/reject, inverses, and a geometric product of blades whose result is an additive blade-list
`Multivector`; several multivector-level operations (the multivector × multivector product, the
general blade sum) remained unimplemented at v0.1.1. There are no versors, no transformations beyond
project/reject, no exponentials or logarithms, and no meet or join. Development stopped in November
2022.

#### Capability matrix

| Capability | Fontijne Ch. 5 (Gallant) | TbGAL | GeometricAlgebra.jl | NuGA.NET |
|---|---|---|---|---|
| Arbitrary symmetric metric `M` | products and duals in any `M`; simplification limited to four signatures | no — diagonal `(p, q)` only | no — Euclidean only | yes — any symmetric `M`, possibly singular |
| Degenerate metrics | no (simplification fails for ≥ 2-dimensional null subspaces) | no | no | yes — canonical zeros, singular Sylvester, Galilean PGA |
| Outer product | yes | yes | yes | yes, plus slerp and Karcher mean |
| Metric products (contractions) | left contraction via dual of outer product; others derived | `lcont`, `rcont`, `hip`, `sp`, `dot` | left contraction (Euclidean) | metric contractions per family |
| Dual | Euclidean and general-metric duals | `dual` / `undual` | w.r.t. a containing blade or the pseudoscalar (Euclidean) | dual / undual, plus Hodge data |
| Join and meet | join by SVD; meet via the join relation | not in the documented operation set | not provided | join and meet, plus containment, distances, angles |
| Blade addition | blade-preserving: same grade, meet of grade `k` or `k−1`; otherwise a blade list | scalar cases only; general case raises `NotSupportedError` | grade-1 pairs and pseudoscalars; general blade sum unimplemented at v0.1.1 | blade-preserving: same grade, parallel frames |
| Versor representation | factor matrix + `O`, `W`, `M_F` admin | geometric-product factored | none | similitude: scale + reflection normals |
| Versor composition (geometric product) | simplification, four signatures only | simplification updates, diagonal metrics | — (no versors) | factor concatenation + on-demand normalization; exp/log round trip in the identity component |
| Versor application (sandwich) | factor-by-factor reflections | even/odd versors, rotors | — | `MapSubspace` / `MapVector` / `MapBivector` / `MapSimilitude` |
| Bivector exponential | 2-blades with scalar square only | not provided | not provided | arbitrary bivectors, any family — matrix exponential of `L = C·M` (structured kernels, overflow guard) |
| Bivector / rotor logarithm | not provided (future work) | not provided | not provided | principal logarithm; Cayley transform |
| Bivector eigenstructure | — | — | — | invariant and commuting subspaces, blade decomposition (all five families) |
| Cross-metric infrastructure | — | predefined model spaces | — | Witt/Sylvester/bilinear converters; bit-for-bit cross-representation validation |
| Numerical kernels | LAPACK via Colt; no error analysis | Eigen; one global tolerance | Julia `LinearAlgebra` | compensated, error-free; per-algorithm tolerances |
| Validation | benchmarks vs the additive MV implementation | unit tests (Google Test, GATL) | CI + Codecov | xunit tests + the accuracy evaluators (extended-precision references) |
| Storage / time | `O(n²)`; `O(n³)` ops (geometric product `O(n⁴)` general, `O(n³)` diagonal) | `1 + n²` coefficients worst case; `O(n³)` ops | `O(n²)`; `O(n³)` products | `O(n²)`; `O(n³)` kernels; per-algorithm costs in the Math Guide |
| Documentation | thesis chapter | README + AACA paper | Documenter docs | 35-page Math Guide + 47-page API Guide + samples and walkthroughs |

#### Where NuGA.NET stands

Within this family, NuGA.NET, with its ports, is the only implementation that runs over arbitrary
symmetric, possibly degenerate metrics; the only one that exponentiates arbitrary bivectors and
recovers their principal logarithms; and the only one whose numerics are compensated, error-free,
and validated against extended-precision references. Its limits, in the family's own terms: the
factored classes keep to blade-preserving operations, the boundary that Chapter 5 argued for when it
wrote that "only 'blade-preserving' addition should be allowed". Sums of different grades need the
`GeometricAlgebra` namespace, whose cost grows with the number of stored terms, up to `2ⁿ`.
Similitude composition concatenates factors rather than simplifying them, relying on on-demand
normalization and the exp/log round trip for a reduced form in the identity component.

## Citation

If you use NuGA.NET in academic or scientific work, please cite the Zenodo archive of NuGApy,
https://doi.org/10.5281/zenodo.25012349:

> Ahmad Hosny Eid. (2026). *NuGApy: Numerical geometric algebra for Python — over real quadratic spaces of any signature* (v0.15.0). Zenodo. https://doi.org/10.5281/zenodo.25012349

```bibtex
@software{nugapy_25012349,
  author       = {Hosny Eid, Ahmad},
  title        = {NuGApy: Numerical geometric algebra for Python — over real quadratic spaces of any signature},
  year         = {2026},
  publisher    = {Zenodo},
  version      = {v0.15.0},
  doi          = {10.5281/zenodo.25012349},
  url          = {https://doi.org/10.5281/zenodo.25012349}
}
```

## License

Released under the [MIT License](LICENSE). Copyright (c) 2026 Ahmad Hosny Eid.
