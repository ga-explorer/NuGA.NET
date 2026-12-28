# Bilinear forms

A bilinear form is a number b(x, y) = xᵀ B y that is linear in two vectors, such as an inertia, a stiffness, a weight or a
power. `BilinearForm<TSpace>` holds one on any quadratic space. Its values do not depend on the metric, so it works in every
space, including the one of PGA. The metric matters only for the conversions and the principal axes.

```csharp
// A building with three floors. The masses are in tonnes, and the stiffnesses in MN/m.
var space = EuclideanQuadraticSpace.Euclidean(3);
var mass = BilinearForm.FromMatrix(space, DenseMatrix.OfDiagonalArray([20, 20, 15]));
var stiffness = BilinearForm.FromMatrix(space, DenseMatrix.OfArray(new double[,] { { 40, -20, 0 }, { -20, 35, -15 }, { 0, -15, 15 } }));
var energy = stiffness.EvaluateQuadratic(DenseVector.OfArray([0.01, 0.02, 0.03])) / 2;       // 0.00275 MJ

var modes = stiffness.GetPrincipalAxes(mass);                        // K v = λ M v
var frequencies = modes.Values.Select(v => Math.Sqrt(1000 * v) / (2 * Math.PI)).ToArray();   // 2.375, 6.099 and 8.802 Hz

// A model with two coordinates: the displacement of the roof, and the bending between the floors
var f = Outermorphism.FromMatrix(EuclideanQuadraticSpace.Euclidean(2), space, DenseMatrix.OfArray(new double[,] { { 0.4, 1 }, { 0.75, 0.5 }, { 1, -1 } }));
var small = stiffness.PullBack(f).GetPrincipalAxes(mass.PullBack(f));                        // 2.375 and 6.104 Hz

// Correlations that were measured one by one do not belong together. This is the nearest matrix that can be a covariance.
var measured = BilinearForm.FromMatrix(space, DenseMatrix.OfArray(new double[,] { { 1, 0.9, 0.2 }, { 0.9, 1, 0.9 }, { 0.2, 0.9, 1 } }));
var signature = measured.Signature;                                  // (2, 1, 0)
var nearest = measured.NearestPositive().GetMatrix();                // the first row is 1.0407, 0.8377, 0.2407
```

| Member | Purpose |
| --- | --- |
| `BilinearForm.FromMatrix(space, matrix)`, `FromMetric(space)` | The form xᵀ B y, and the inner product of the space. |
| `BilinearForm.FromOperator(map)`, `FromBivector(bivector)` | The forms ⟨x, f(y)⟩ and ⟨x, K·y⟩. |
| `Evaluate(x, y)`, `EvaluateQuadratic(x)`, `EvaluateMany(x, y)` | b(x, y), b(x, x), and the matrix of all values for the columns of two matrices, or of one with itself. |
| `EvaluateBlades(x, y)`, `CompoundMatrix(grade)` | The extension to blades, det(b(xᵢ, yⱼ)), and its matrix for the basis blades of a grade. |
| `+`, `-`, `*`, `/`, `Transpose()`, `SymmetricPart()`, `SkewPart()` | Sums, products with a number, b(y, x), and the two parts. |
| `IsSymmetric()`, `IsSkew()`, `Rank`, `IsDegenerate` | Properties. The rank does not depend on the units of the coordinates. |
| `Signature`, `IsPositiveDefinite()`, `IsPositiveSemidefinite()`, `IsIndefinite()` | The numbers of positive, negative and zero squares of the symmetric part, and what follows from them. |
| `Radical()`, `OrthogonalComplement(subspace)` | The subspace of all x with b(y, x) = 0 for all y, and the one of all y with b(x, y) = 0 for the x of a subspace. |
| `PullBack(map)` | The form b(f(x), f(y)) on the input space of a map. |
| `ToOperator()`, `ToBivector()`, `ToQuadraticSpace()` | The operator f with b(x, y) = ⟨x, f(y)⟩, the bivector of the skew part, and the `SylvesterQuadraticSpace` with the symmetric part as its metric. The first two need a metric that is not degenerate. |
| `GetPrincipalAxes(relativeTo)` | The solutions of B v = λ M v for a symmetric form, as `PrincipalAxes<TSpace>`. M is the metric or the matrix of a second form, and it must be positive definite. |
| `NearestPositive(lowerLimit, relativeTo)` | The nearest symmetric form without principal values below a limit. |

The members that take or return a subspace or a bivector are extension methods, one set for each class of the space.
`PrincipalAxes<TSpace>` has the `Values` in ascending order and the `Vectors`, one axis in each column. `Subspace(first, count)`
is the outer product of some axes, and `ToForm(values)` the form with these axes and, if given, with other values.
