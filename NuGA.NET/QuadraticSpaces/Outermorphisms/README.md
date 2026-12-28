# Outermorphisms

An outermorphism extends a linear map x ↦ A x to blades by f(a ∧ b) = f(a) ∧ f(b). `Outermorphism<TInSpace, TOutSpace>` maps
between two quadratic spaces, which can have different dimensions, metrics and classes. `Outermorphism<TSpace>` is the subclass
for one space. The static class `Outermorphism` has the factories.

```csharp
// A map from a space with signature (3, 1) to a Euclidean space.
var space = CanonicalQuadraticSpace.FromSignature(3, 1, 0);
var output = EuclideanQuadraticSpace.Euclidean(3);
var f = Outermorphism.FromMatrix(space, output, DenseMatrix.OfArray(new double[,] { { 1, 0, 0, 1 }, { 0, 2, 0, 0 }, { 0, 0, 1, 1 } }));

var (a, b) = (space.Vector(1, 0, 0, 0), space.Vector(0, 1, 1, 0));
var y = f.MapVector(DenseVector.OfArray([1, 2, 3, 4]));                               // (5, 4, 7)
var isSame = f.MapSubspace(a.GaOp(b)).IsSameSubspace(f.MapSubspace(a).GaOp(f.MapSubspace(b)));  // true
var kernel = f.Kernel();                                                              // the line of (1, 0, 1, -1)

// The adjoint moves the map to the other side of an inner product.
var (u, v) = (DenseVector.OfArray([1, 2, 3, 4]), DenseVector.OfArray([1, -1, 2]));
var left = output.InnerProduct(f.MapVector(u), v);                                    // 15
var right = space.InnerProduct(u, f.Adjoint().MapVector(v));                          // 15

// A map of one space has a determinant and more. A mirror is its own inverse.
var mirror = Outermorphism.HyperplaneReflection(space, DenseVector.OfArray([1, 1, 0, 0]));
var determinant = mirror.Determinant();                                               // -1
```

Use a similitude for rotations, motors and conformal maps, because it is more accurate. Use an outermorphism
for maps between two spaces, and for maps that are not similitudes, such as projections, stretches and cameras. The
outermorphisms of `NuGA.NET.GeometricAlgebra` map full multivectors within one algebra and use no metric.

## Factories

| Member | Purpose |
| --- | --- |
| `FromMatrix(inputSpace, outputSpace, matrix)`, `FromMatrix(space, matrix)` | The map with a given matrix. |
| `FromImages` | The map that takes the basis vector i to the vector i of a list. |
| `FromFrames` | The map that takes the columns of one matrix to those of another one, in the sense of least squares. |
| `CoordinateSelection`, `CoordinateEmbedding` | Keeps some coordinates, such as some channels of a signal, or puts them at given places. |
| `Identity`, `Scaling` | The identity, and the multiplication by a factor. |
| `FromSimilitude` | The matrix of a similitude. |
| `HyperplaneReflection`, `HyperplaneProjection` | The reflection in the hyperplane with a normal, and the projection on it. A null normal is an error. |
| `SubspaceReflection`, `SubspaceProjection`, `SubspaceRejection` | 2P - 1, the metric projection P, and 1 - P. A null subspace is an error. |
| `ChangeOfCoordinates` | An isometry between two spaces with the same signature, such as the canonical and the Witt layout. It agrees with the converters. |
| `FromBivector` | The skew-adjoint operator x ↦ B·x. `OuterDerivation.FromBivector` gives the rotation that it generates. |
| `SubspaceEmbedding` | An isometry from a small canonical space, with the dimension and the signature of a subspace that is not null, to the subspace. |
| `DirectSum` | (x, y) ↦ (f(x), g(y)). The spaces are needed unless all maps are between Euclidean spaces. |

## Mapping

| Member | Purpose |
| --- | --- |
| `MapVector`, `MapColumnVectors` | A x for one vector, or for the columns of a matrix. |
| `MapSubspace` | The image of a blade, with weight and orientation. If the map lowers the dimension of the subspace, the result is the zero blade. |
| `MapBivector` | The bivector with the coefficients A C Aᵀ, exactly skew-symmetric. |
| `MapMultivector` | The image of a coordinate multivector. |
| `MapHyperplaneNormal`, `MapDualSubspace` | Normals of hyperplanes, and dual (IPNS) blades, of an invertible map. They need the inverse adjoint and not A. |
| `PullBack` | All vectors whose image lies in a subspace of the output space, for example the plane of an image line. |

## Properties and operations

| Member | Purpose |
| --- | --- |
| `InputSpace`, `OutputSpace`, `GetMatrix()` | The two spaces, and a copy of the matrix. |
| `Rank`, `IsInjective`, `IsSurjective`, `IsInvertible`, `Kernel()`, `Image()` | The rank uses the rank tolerance, relative to the largest singular value. |
| `Compose(first)`, `Inverse()` | Composition and inverse. |
| `Solve(y)`, `SolveMany(columns)` | The x with f(x) = y. It has a smaller error than the inverse map, and it keeps its factors for the next vector. |
| `SolveLeastSquares(y)` | The shortest x for which f(x) is as near as possible to y, in the lengths of the two metrics. |
| `Outermorphism.GetMean(maps, weights)` | The map m with Σ wᵢ log(m⁻¹ fᵢ) = 0, for invertible maps between the same spaces. The mean of similitudes is a similitude. |
| `Outermorphism.RandomWithSingularValues` | A random map with given stretches. |
| `Transpose()`, `Adjoint()` | The map with the matrix Aᵀ, and the map with f(X)·Y = X·f̄(Y). The adjoint needs an input space with a metric that is not degenerate. |
| `InverseTranspose()`, `InverseAdjoint()` | The maps for the coefficients and for the normals of hyperplanes. |
| `CompoundMatrix(grade)` | The matrix of the map on k-vectors. |
| `Restrict(subspace)`, `RestrictOutput(subspace)` | The map limited to a subspace of the input space, or the part of the images in a subspace of the output space, in coordinates of `SubspaceEmbedding`. |
| `Interpolate(other, t)` | f exp(t log(f⁻¹ g)), which is f at t = 0 and g at t = 1. Both maps must be invertible, and f⁻¹ g needs a real logarithm. |

## Only for one space (`Outermorphism<TSpace>`)

| Member | Purpose |
| --- | --- |
| `Power(exponent)`, `GetInvariantEigenspaces()` | A power, and the subspaces that the map keeps, by eigenvalue. |
| `Trace()`, `CharacteristicCoefficients()` | The traces of the map on the k-vectors for k = 0, …, n, which do not depend on the coordinates: 1, the trace, …, the determinant. |
| `SymmetricPart()`, `SkewPart()`, `SkewBivector()` | The self-adjoint part, the part x ↦ B·x, and its bivector B. The metric must not be degenerate. |
| `Log()`, `FractionalPower(exponent)` | The generator of the map, as an `OuterDerivation`, and exp(p log f). The square root is the power 1/2. They throw if a real eigenvalue is negative or 0, except for a rotation by 180°. |
| `ConjugateBy(change)` | The same operator for another observer, g ∘ f ∘ g⁻¹. |
| `GetOrder(maxOrder)`, `IsFiniteOrder(maxOrder)` | The smallest k > 0 with fᵏ = 1, or null, and whether there is one. |
| `VolumePreservingPart()` | The map divided by the n-th root of the size of its determinant. |
| `BoostAndRotation(observer)` | The parts f = `Boost` ∘ `Rotation` of a Lorentz transformation for an observer. |
| `ToXGaOutermorphism()`, `Outermorphism.FromXGaOutermorphism` | Conversions to and from the outermorphisms of `NuGA.NET.GeometricAlgebra`. |

The factories for similitudes, reflections and projections also accept a second space with the same dimension and metric matrix.
`MapVector`, `MapSubspace` and `MapBivector` also accept the tangents of `NuGA.NET.QuadraticSpaces.Calculus`.

## Classification and conversion to similitudes

| Member | Purpose |
| --- | --- |
| `IsIsometry()` | The map keeps all inner products. The spaces can have different dimensions. |
| `IsSimilarity()`, `GetSimilarityFactor()` | The map keeps all inner products up to a common positive factor, which is the square of the similarity factor. |
| `IsAutomorphism()` | The map is invertible and both spaces have the same metric matrix. The map need not keep the metric. |
| `IsSimilitude()` | An automorphism that is a similarity. `ToSimilitude()` works for it. |
| `IsRotation()` | A similitude with the factor 1 and the determinant 1. |
| `IsOrientationPreserving()` | The determinant is positive. |
| `IsZero()`, `IsScaling()`, `IsIdentity()` | x ↦ 0, x ↦ c x and x ↦ x. |
| `IsProjection()`, `IsOrthogonalProjection()`, `IsInvolution()` | f(f(x)) = f(x), the same with a self-adjoint map, and f(f(x)) = x. Only for one space. |
| `IsSelfAdjoint()`, `IsSkewAdjoint()`, `IsNormal()` | f̄ = f, f̄ = -f and f f̄ = f̄ f. Only for one space. |
| `Classify()` | All of these as `OutermorphismKinds` flags. |
| `ToSimilitude()`, `TryToSimilitude()` | The similitude of the input space with the same matrix. If there is none, the first method throws and the second one returns null. The two spaces need the same metric matrix, but not the same class. |
| `NearestSimilitude()` | The similitude with the smallest squared error over an orthonormal basis. Both spaces need the same positive definite metric. |

The tests share their results, so a second one costs almost nothing. They are relative to the size of the matrix. They do not
tell a measured rotation, with errors above the rounding errors, from other maps. For that, use `NearestSimilitude()`.

## Determinants, stretches and decompositions

| Member | Purpose |
| --- | --- |
| `Determinant()`, `SignAndLogDeterminant()` | The number with f(I) = det(f) I' for the pseudoscalars of the coordinates, and its sign and logarithm, which cannot overflow. The dimensions must be equal. |
| `Adjugate()` | The map with the matrix adj(A). It also exists for a singular map. |
| `VolumeFactor()`, `VolumeFactor(subspace)` | The factor of the metric volume in the whole input space, or in a subspace: a length for a vector, an area for a 2-blade. |
| `Norm()`, `ConditionNumber(grade)` | The largest stretch, and the ratio of the largest to the smallest factor for the volume of a k-blade. |
| `DistanceToIsometry()` | The size √(Σ log² sᵢ) of the logarithms of the stretches. |
| `SingularValueDecomposition()` | The principal directions and stretches, as an `OutermorphismSvd`. `LargestGain(grade)` and `SmallestGain(grade)` are the largest and the smallest factor for the volume of a k-blade, and `InputSubspace(grade)` and `OutputSubspace(grade)` are the blade that grows most and the direction of its image. |
| `PolarDecomposition()` | The parts with f = `Isometry` ∘ `Stretch` = `OutputStretch()` ∘ `Isometry`. |
| `LowRankApproximation(rank)` | The nearest map whose image has at most `rank` dimensions. |
| `Pseudoinverse(rank)` | The map that takes y to the shortest x for which f(x) is as near as possible to y. Lengths are those of the two metrics, so a metric can hold the weights of measurements. `rank` keeps only the largest stretches, which suppresses noise. |

The last seven rows, except the volume factor, need positive definite metrics. There are two exceptions: an invertible map has
a pseudoinverse in every metric, and an invertible map between other metrics that are not degenerate can have a polar
decomposition. If it has none, `PolarDecomposition()` throws.

## Generators of flows (`OuterDerivation<TSpace>`)

The extension D(a ∧ b) = D(a) ∧ b + a ∧ D(b) of a linear operator is the velocity of a linear flow. If vectors move by x' = D
x, every blade, bivector and multivector moves by X' = D(X).

| Member | Purpose |
| --- | --- |
| `OuterDerivation.FromMatrix`, `OuterDerivation.FromBivector` | The derivation with a given matrix, and x ↦ B·x. |
| `Exp(time)` | The outermorphism exp(t D) that moves every object by a time. |
| `OuterDerivation.MagnusExp` | The flow of a derivation that depends on the time, from a function or from samples. The error is of fourth order in the size of the steps. |
| `MapVector`, `MapBivector`, `MapMultivector` | The rate of an object. |
| `RateOf(subspace)` | A blade with its rate, as a `SubspaceTangent`. |
| `Commutator(other)`, `+`, `-`, `*`, `/` | D E - E D, sums, and products with a number. |
| `Trace()`, `SymmetricPart()`, `SkewBivector()` | The relative rate of the volume, the rate of strain and the angular velocity. |
| `GeneratesIsometries()`, `CompoundMatrix(grade)`, `ToOutermorphism()` | Whether the flow keeps all inner products, the matrix on k-vectors, and the outermorphism of the same operator. |

## The parts of a deformation

```csharp
// The deformation of a sheet, which stretches and turns it.
var plane = EuclideanQuadraticSpace.Euclidean(2);
var f = Outermorphism.FromMatrix(plane, DenseMatrix.OfArray(new double[,] { { 1.2, 0.5 }, { 0, 0.9 } }));

// The stretches, and the parts "first stretch, then turn".
var stretches = f.SingularValueDecomposition().SingularValues;       // 1.3709 and 0.7878
var area = f.Determinant();                                          // 1.08
var (_, isometry, stretch) = f.PolarDecomposition();                 // f = isometry ∘ stretch
var turn = isometry.ToSimilitude();                                  // a rotation by 13.39 degrees
var kinds = isometry.Classify();                                     // Isometry, Similitude, Rotation and others

// The constant velocity that gives this deformation after the time 1, and the state after half of it.
var velocity = f.Log();
var growth = Math.Exp(velocity.Trace());                             // 1.08
var half = velocity.Exp(0.5);                                        // half ∘ half = f
```

## Measurements with different weights

```csharp
// Three sensors measure two numbers. The metric of the measurements holds the inverse variances.
var state = EuclideanQuadraticSpace.Euclidean(2);
var measured = SylvesterQuadraticSpace.Sylvester(DenseMatrix.OfDiagonalArray([1 / (0.1 * 0.1), 1 / (0.1 * 0.1), 1]));
var f = Outermorphism.FromMatrix(state, measured, DenseMatrix.OfArray(new double[,] { { 1, 0 }, { 1, 1 }, { 0, 1 } }));
var best = f.Pseudoinverse().MapVector(DenseVector.OfArray([1, 3, 5]));   // (0.9706, 2.0588)
```

## Voltages and currents

```csharp
// Voltages and currents of a balanced load at one instant. The current lags by 30 degrees.
var u = DenseVector.Create(3, k => 325 * Math.Cos(0.7 - 2 * Math.PI * k / 3));
var i = DenseVector.Create(3, k => 10 * Math.Cos(0.7 - 2 * Math.PI * k / 3 - Math.PI / 6));

var clarke = new ClarkeTransform(3).GetPlaneOutermorphism();         // from 3 phases to the plane (alpha, beta)
var phases = clarke.InputSpace;
var bivector = phases.BivectorFromOuterProduct(u, i);                // the bivector u ∧ i of the phases
var image = clarke.MapBivector(bivector);

// The active power and the size of the reactive power, 3/2 U I cos and 3/2 U I sin, are the same in both spaces.
var active = clarke.MapVector(u).DotProduct(clarke.MapVector(i));    // 4221.874
var reactive = image.Magnitude();                                    // 2437.5

// With an offset in all three currents, the bivector of the phases changes. The one of the plane does not.
var other = phases.BivectorFromOuterProduct(u, i + 2);
var (inPhases, inPlane) = (other.Magnitude(), clarke.MapBivector(other).Magnitude());
```

## Affine maps, homographies and cameras

`PGaGeometricSpace` creates maps of points that take flats to flats but need not be rigid motions.

| Method of `PGaGeometricSpace` | Map |
| --- | --- |
| `AffineMap(linear, translation, outputSpace)` | x ↦ L x + t. L need not be invertible or square. |
| `Homography(matrix, outputSpace)` | (x, 1) ↦ H (x, 1) for an invertible matrix H. |
| `PinholeCamera(calibration, rotation, translation, imageSpace)` | (u, 1) ∝ K (R x + t). R and t take the coordinates of the world to those of the camera, which looks along its last axis. |
| `MotorMap(motor)` | A motor as such a map, to compose it with a camera. |

| Member of `PGaProjectiveMap` | Purpose |
| --- | --- |
| `MapPoint(point)`, `Depth(point)` | The image of a point, and its last homogeneous coordinate. A camera sees a point if its depth is positive. |
| `MapFlat(flat)`, `MapDualFlat(dualFlat)` | The image of a flat in the main form of PGA, where vectors are planes, and in the dual form, where vectors are points. |
| `PullBackFlat(flat)`, `PullBackDualFlat(dualFlat)` | All points whose image lies in a flat: the line of sight of an image point, or the plane of an image line. |
| `GetCenter()`, `Compose(first)`, `Inverse()`, `IsAffine`, `Outermorphism` | The centre of a camera, composition and inverse, whether finite points have finite images, and the map as an outermorphism of the dual form. |
| `GetCameraParameters()` | The calibration, rotation and translation of a camera, for example of a fitted one. |
| `GetLinearPart()` | The matrix L of an affine map, as an outermorphism of the Euclidean spaces. It has stretches and a polar decomposition. The whole map has none, because the metric of PGA is degenerate. |
| `TryToMotor()`, `Interpolate(other, t)` | The versor with the same effect on points, or null if there is none, and the affine map between two affine maps. |

The pose of a camera from the images of known points and edges, with simulated data:

```csharp
var space = PGaGeometricSpace.Create(3);
var poses = MotorStates.Create(space);
var random = new Random(4);
var camera = space.PinholeCamera(DenseMatrix.OfArray(new double[,] { { 800, 0, 320 }, { 0, 800, 240 }, { 0, 0, 1 } }));

// Eight known points and eight known edges of a building, in front of the camera.
RealVector Position() => DenseVector.OfArray([4 * random.NextDouble() - 2, 4 * random.NextDouble() - 2, 6 + 4 * random.NextDouble()]);
var points = Enumerable.Range(0, 8).Select(_ => Position()).ToArray();
var corners = Enumerable.Range(0, 8).Select(_ => Position()).ToArray();
var edges = Enumerable.Range(0, 8).Select(_ => Position() - Position()).ToArray();

// What the camera sees from the true pose, with errors of 0.5 pixels. One point has a wrong match.
var (rotation, translation, _) = poses.Decode(poses.Exp(DenseVector.OfArray([0.05, -0.1, 0.08, 0.3, -0.2, 0.1])));
RealVector See(RealVector x)
    => camera.MapPoint(rotation.TransposeThisAndMultiply(x - translation))
       + 0.5 * DenseVector.Create(2, _ => MathNet.Numerics.Distributions.Normal.Sample(random, 0, 1));
var seen = points.Select(See).ToArray();
var starts = corners.Select(See).ToArray();
var ends = corners.Zip(edges, (x, d) => See(x + 0.4 * d)).ToArray();
seen[3] += DenseVector.OfArray([60, -40]);

var start = poses.CreateGaussian(poses.Exp(new DenseVector(6)), poses.GetCovariance(0.5, 0.2));
var filter = MotorFilter.Create(start, loss: new StudentTLoss());
var noise = Covariance.FromVariance(2, 0.25);
filter.Update(filter.Measurements.CameraLines(camera, corners, edges, starts, ends, noise));
var weights = filter.Update(filter.Measurements.CameraPoints(camera, points, seen, noise)).Weights!;
var error = poses.Decode(filter.Mean).Translation - translation;     // about 1 cm at distances of 6 to 10 m
```

`ProjectiveMapFit` in `Estimation` finds such maps from measured points and lines.

## Accuracy

`Validations/Outermorphisms/OutermorphismAccuracyEvaluator.cs` compares all operations, also the decompositions, exponentials and logarithms, with 128-bit arithmetic, for square, wide
and tall matrices between spaces of every class. The errors are small multiples of κ·ε, where κ is the condition number of the
problem, also for nearly singular matrices and for rows of very different sizes. If a map almost collapses a blade, κ is large
and its image has few correct digits.
