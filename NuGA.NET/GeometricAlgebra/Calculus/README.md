# Derivatives of functions of multivectors

`XGaFloat64Calculus` differentiates functions of multivectors and k-vectors, in any metric and to any order. The definitions
are those of Hestenes and Sobczyk, *Clifford Algebra to Geometric Calculus*, chapter 2, and of Hitzer, *Multivector
Differential Calculus* (2002). The derivatives are exact up to rounding: there is no step size.

```csharp
var ga = XGaFloat64Processor.Euclidean;
var x = ga.Vector(1, 2, 3);
var a = ga.Vector(0, 1, 0);

// The derivative of x² along a is 2 a·x.
var value = XGaFloat64Calculus.Differential(y => y.Gp(y), x, a);

// ∂(log|x|) = x / x²
var gradient = XGaFloat64Calculus.Gradient(y => y.Norm().Log(), x, 3);

// The second derivative of the inverse along a.
var second = XGaFloat64Calculus.HigherDifferential(y => y.Inverse(), x, a, 2);
```

| Type | Contents |
| --- | --- |
| `XGaFloat64MultivectorJet` | A multivector with its derivatives, the type of the argument of the function. It has the products, involutions, duals, grade parts and norms of multivectors, and `Inverse`, `VersorInverse` and `Exp`. |
| `Float64ScalarJet` (`Scalars`) | A number with its derivatives, for example the result of `Norm`. It has the elementary functions. |
| `XGaFloat64Calculus` | The operators. |

| Operator | Result |
| --- | --- |
| `Differential`, `ValueAndDifferential` | The derivative in a direction. It exists in every metric. |
| `HigherDifferential`, `MixedDifferential` | Derivatives of higher order in one direction, or in several. |
| `Derivative` | The multivector derivative ∂F, from the left or the right, for the variable grades and subspace that you choose. |
| `Gradient`, `VectorDerivative`, `Divergence`, `Curl`, `Laplacian` | Derivatives by a vector. |
| `Adjoint`, `Jacobian`, `SimplicialDerivative` | The adjoint and the matrix of the differential, and the derivative by several vectors. |
| `VersorMap`, `OutermorphismMap` | Maps for which the versor, or the images of the basis vectors, can be variables too. |

* A processor has no fixed number of dimensions, so the operators that sum over a basis take the number of dimensions n, or a
  frame of the subspace in which the variable moves.
* The sums need reciprocal vectors, which a degenerate metric does not have. There they throw
  `InvalidOperationException`, unless you pass `DerivativePairing.Euclidean`.
* Fixed multivectors can be arguments of the methods of a jet. To call a method on a fixed multivector `m`, write
  `XGaFloat64MultivectorJet.Constant(y.Truncation, m)`.

## Curved surfaces

`XGaFloat64VectorManifold` describes a curved surface of any dimension, in a space with any metric. It comes from a
parametrisation or from equations. `At` gives the geometry at one point (`XGaFloat64ManifoldPoint`).

```csharp
var ga = XGaFloat64Processor.Euclidean;
XGaFloat64Vector e1 = ga.VectorTerm(0), e2 = ga.VectorTerm(1), e3 = ga.VectorTerm(2);

// A torus from a parametrisation.
var torus = XGaFloat64VectorManifold.FromParametrization(ga, 3, 2, c =>
{
    var w = 2 + 0.5 * c[1].Cos();
    return XGaFloat64MultivectorJet.FromScalar(e1, w * c[0].Cos())
           + XGaFloat64MultivectorJet.FromScalar(e2, w * c[0].Sin())
           + XGaFloat64MultivectorJet.FromScalar(e3, 0.5 * c[1].Sin());
});
var p = torus.At(0.3, 1.0);
var gaussian = p.SectionalCurvature(p.TangentVectors[0], p.TangentVectors[1]);

// The same surface from an equation, and the Laplacian of a function on it.
var surface = XGaFloat64VectorManifold.FromEquations(ga, 3,
    y => ((y[0] * y[0] + y[1] * y[1]).Sqrt() - 2).Pow(2) + y[2] * y[2]);
var laplacian = surface.At(p.Position).Laplacian(y => y[0] * y[2]);
```

| Members of `XGaFloat64ManifoldPoint` | Result |
| --- | --- |
| `TangentBlade`, `TangentVectors`, `ReciprocalVectors`, `GramMatrix`, `GetNormal`, `Project` | The tangent space, and the projection onto it. |
| `DirectionalDerivative`, `VectorDerivative`, `CovariantDerivative`, `CovariantVectorDerivative` | Derivatives of fields along the surface. The covariant ones are projected onto the tangent space. |
| `Gradient`, `Divergence`, `Curl`, `Laplacian` | Operators on the surface. |
| `SecondFundamentalForm`, `ShapeBivector`, `ShapeOperator`, `PrincipalCurvatures`, `MeanCurvature`, `MeanCurvatureVector` | How the surface bends in the space. |
| `CurvatureBivector`, `SectionalCurvature`, `RicciCurvature`, `ScalarCurvature` | The inner curvature. |

* A field is a function of the position vector. The methods whose names end in `InCoordinates` take a function of the
  coordinates of the parametrisation.
* The tangent space must not be degenerate. The cost grows as 2ⁿ, so this is for low dimensions.
* `XGaFloat64ConformalSpace` accepts jets as well, through the methods in `XGaFloat64ConformalJetUtils`.

## Many dimensions and checks

For blades, bivectors and similitudes in many dimensions use `QuadraticSpaces/Calculus`, whose cost is polynomial in the
dimension. `Validations/MultivectorCalculusAccuracyEvaluator.cs` compares the derivatives with a 128-bit reference.
