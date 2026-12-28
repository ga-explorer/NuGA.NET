# Alternating and differential forms

An `XGaFloat64AlternatingForm` is a number ω(v₁, …, vₖ) that is linear in k vectors and changes its sign when two of them change
places. A form of degree 1 is a linear form. An `XGaFloat64DifferentialForm` is an alternating form at every point, with an
exact exterior derivative. The forms work in every metric, also in the degenerate one of PGA. Symmetric forms, such as an
inertia, are in [`QuadraticSpaces/Forms`](../../QuadraticSpaces/Forms/README.md).

```csharp
using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Calculus.Integration;
using NuGA.NET.GeometricAlgebra.Forms;
using static System.Math;

var ga = XGaFloat64Processor.Euclidean;
// The work of the force (y, x, -9.81) along a part of a helix, and the potential of the force
XGaFloat64Vector[] e = [ga.Vector(1, 0, 0), ga.Vector(0, 1, 0), ga.Vector(0, 0, 1)];
var origin = ga.VectorZero;
var force = XGaFloat64DifferentialForm.FromComponents(ga, 3, 1, ([0], x => x[1]), ([1], x => x[0]))
    - 9.81 * XGaFloat64DifferentialForm.Coordinate(ga, 3, 2);
var helix = XGaFloat64IntegrationDomain.Curve(ga, 3, t => XGaFloat64MultivectorJet.FromScalar(e[0], t.Cos())
    + XGaFloat64MultivectorJet.FromScalar(e[1], t.Sin()) + XGaFloat64MultivectorJet.FromScalar(e[2], 0.1 * t), 0, PI / 4);
var work = force.Integrate(helix);                                      // -0.27048 J
var isClosed = force.IsClosed([e[0], ga.Vector(0, 1, 1)]);              // true, so the work depends only on the end points
var potential = force.GetPotential();
var end = ga.Vector(Sqrt(0.5), Sqrt(0.5), 0.025 * PI);
var difference = potential.At(end).Evaluate() - potential.At(e[0]).Evaluate();       // -0.27048 J

// Faraday's law for a ring of 10 cm, in a magnetic field along its axis that falls by 50π T/s
var electric = XGaFloat64DifferentialForm.FromComponents(ga, 3, 1, ([0], x => x[1] * (-25 * PI)), ([1], x => x[0] * (25 * PI)));
var disk = XGaFloat64IntegrationDomain.FromParametrization(ga, 3,
    u => XGaFloat64MultivectorJet.FromScalar(e[0], u[0] * u[1].Cos()) + XGaFloat64MultivectorJet.FromScalar(e[1], u[0] * u[1].Sin()),
    [(0, 0.1), (0, 2 * PI)], [false, true]);
var voltage = electric.Integrate(disk.GetBoundary()!);                                // 4.9348 V along the ring
var flux = electric.ExteriorDerivative().Integrate(disk);                          // 4.9348, the same through the disk

// The area that a three-phase voltage sweeps in one period. A drop in phase 2 tilts its plane.
var period = XGaFloat64IntegrationDomain.Curve(ga, 3,
    t => XGaFloat64MultivectorJet.FromScalar(e[0], 325 * t.Cos()) + XGaFloat64MultivectorJet.FromScalar(e[1], 260 * (t - 2 * PI / 3).Cos())
        + XGaFloat64MultivectorJet.FromScalar(e[2], 325 * (t + 2 * PI / 3).Cos()), 0, 2 * PI, true);
var area = period.GetCone(origin).GetDirectedMeasure();                            // 229899 e01 - 287374 e02 + 229899 e12
```

## Alternating forms

| Member | Purpose |
| --- | --- |
| `Linear`, `Coordinate`, `Volume`, `FromKVector`, `FromBilinear` | A linear form, dxⁱ ∧ dxʲ ∧ …, the signed volume, the form of a k-vector, and the skew part of a `BilinearForm`. |
| `Evaluate(vectors)`, `Evaluate(blade)`, `[i, j, …]` | The value for vectors or for a k-vector, and the values for basis vectors. |
| `Wedge`, `InteriorProduct`, `PullBack` | α ∧ β, the form with a vector in the first place, and ω(f(v₁), …) for a matrix or an `Outermorphism`. |
| `ToKVector`, `ToBilinear`, `InnerProduct`, `HodgeDual` | The k-vector, a form of degree 2 as a `BilinearForm`, ⟨α, β⟩ and ⋆ω. Except for `ToBilinear`, they need a metric that is not degenerate. |

## Differential forms

| Member | Purpose |
| --- | --- |
| `FromComponents`, `Function`, `Constant`, `Coordinate` | Σ f(x) dxⁱ ∧ dxʲ ∧ … from functions, a function as a form of degree 0, the same form at every point, and dxⁱ ∧ dxʲ ∧ …. |
| `FromField`, `Flux`, `ToField` | The form of a field of k-vectors, whose integral along a curve is the work of a vector field; the flux of a vector field through a hypersurface; and the field of a form. |
| `At(x)`, `GetComponents(x)` | The alternating form at a point, and its components, also for a point with derivatives. |
| `Wedge`, `InteriorProduct`, `Times`, `PullBack` | Products, and the form in other coordinates. |
| `ExteriorDerivative`, `Codifferential`, `Laplacian`, `HodgeDual` | dω, δω, -(dδ + δd)ω and ⋆ω. They can be nested. |
| `Integrate(domain, order)`, `IntegrateAdaptive(domain, options)` | The integral over an oriented domain whose dimension is the degree. |
| `IsClosed(points, tolerance)`, `GetPotential(center, order)` | Whether dω = 0 at some points, and a form α with dα = ω for a closed form that is smooth on all segments from the center. |

* The components of a form are a function of a `XGaFloat64MultivectorJet`, a multivector with derivatives.
* A surface has the orientation of its normal N if N followed by its tangent vectors has the orientation of the space. This
  gives the sign of a flux.
* `IsClosed` tests some points and is not a proof.
* The number of components grows as 2ⁿ, so the forms are for small dimensions.
