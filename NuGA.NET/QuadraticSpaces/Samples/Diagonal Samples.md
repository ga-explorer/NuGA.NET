# Diagonal metric samples

Twenty samples for `CanonicalQuadraticSpace`, which has a diagonal metric with entries +1, -1 and 0. The samples cover small (3D to 5D), medium (6D to 20D) and large (100D to 1000D) spaces. Every sample compiles against the current API and was run. For a diagonal metric with other values, use `SylvesterQuadraticSpace.Diagonal(...)`.

---

### **Sample 1: Small Dimension (4D) - Special Relativity & Lorentz Boosts**
**Domain:** Computational Physics / Kinematics
**Explanation:** In Special Relativity, spacetime is modeled using a 4D Minkowski metric (signature $-1, 1, 1, 1$). This sample demonstrates creating a spacetime event, generating a Lorentz boost (a metric-aware rotation/similarity map) via a bivector generator, and proving that the spacetime interval (the metric distance squared) is invariant under this transformation.
**Expected Outcome:** The `DistanceSquared` between two events is the same before and after the map, to rounding error.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Demonstrates the invariance of the spacetime interval under Lorentz transformations
    /// using a 4D Minkowski diagonal metric.
    /// </summary>
    public class RelativityLorentzBoostSample
    {
        public static void Execute()
        {
            // 2. Define 4D Minkowski Metric: diag(-1, 1, 1, 1) (Time, X, Y, Z)
            var minkowskiMetric = DenseVector.OfArray(new[] { -1.0, 1.0, 1.0, 1.0 });
            var space = CanonicalQuadraticSpace.Canonical(minkowskiMetric);

            // 3. Define two Spacetime Events (Vectors)
            // Event A: Origin
            var eventA = DenseVector.OfArray(new[] { 0.0, 0.0, 0.0, 0.0 });
            // Event B: 5 seconds later, moving 3 light-seconds in X
            var eventB = DenseVector.OfArray(new[] { 5.0, 3.0, 0.0, 0.0 });

            // 4. Calculate Initial Spacetime Interval (ds^2)
            // ds^2 = -(dt)^2 + (dx)^2 + (dy)^2 + (dz)^2
            double initialInterval = space.DistanceSquared(eventA, eventB);
            Console.WriteLine($"Initial ds^2: {initialInterval}"); // Expected: -25 + 9 = -16 (Timelike)

            // 5. Generate a Lorentz Boost along the X-axis
            // In a symmetric space, the generator B must satisfy B^T * M + M * B = 0.
            // For a boost in the t-x plane with rapidity phi = 0.5:
            double rapidity = 0.5;
            var bivector = DenseMatrix.OfArray(new[,]
            {
                { 0.0, rapidity, 0.0, 0.0 },
                { rapidity, 0.0, 0.0, 0.0 },
                { 0.0, 0.0, 0.0, 0.0 },
                { 0.0, 0.0, 0.0, 0.0 }
            });

            // Create the Similarity Map (e^B)
            var lorentzTransform = space.SimilitudeFromBivectorIsometryGeneratorMatrix(bivector);

            // 6. Apply Transformation to Events
            var mappedEventA = lorentzTransform.MapVector(eventA);
            var mappedEventB = lorentzTransform.MapVector(eventB);

            // 7. Calculate Final Spacetime Interval
            double finalInterval = space.DistanceSquared(mappedEventA, mappedEventB);
            Console.WriteLine($"Transformed ds^2: {finalInterval}");

            // Expected Outcome: initialInterval == finalInterval
            Console.WriteLine($"Is Invariant? {Math.Abs(initialInterval - finalInterval) < space.Tolerances.Geometric}");
        }
    }
}
```

---

### **Sample 2: Medium Dimension (10D) - String Theory Null Planes**
**Domain:** Theoretical Physics / Conformal Geometric Algebra
**Explanation:** In certain string theory formulations or conformal models, spaces like $R^{2,8}$ are used (2 time-like dimensions, 8 space-like). This sample creates a 3-dimensional subspace (a 3-blade) and computes its Orthogonal Complement. In indefinite metrics, complements behave differently than Euclidean space; if a subspace contains null vectors, its intersection with its complement is non-trivial.
**Expected Outcome:** The dual blade (orthogonal complement) will be a 7-dimensional subspace. The cross-Gram matrix between the original 3-blade and its 7-blade complement will be numerically zero, proving metric-orthogonality.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Demonstrates computing the orthogonal complement of a subspace in a 10D
    /// indefinite metric space (signature 2, 8).
    /// </summary>
    public class StringTheorySubspaceSample
    {
        public static void Execute()
        {
            // 1. Define 10D Metric (2 Negative, 8 Positive)
            var metricDiag = DenseVector.OfArray(new[] { -1.0, -1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 });
            var space = CanonicalQuadraticSpace.Canonical(metricDiag);

            // 2. Define a 3D Subspace (A 3-Blade)
            // Creating 3 arbitrary linearly independent column vectors in 10D
            var basisMatrix = DenseMatrix.OfArray(new[,]
            {
                { 1.0, 0.0, 0.5 },
                { 0.0, 1.0, 0.5 },
                { 1.0, 1.0, 0.0 },
                { 0.0, 0.0, 1.0 },
                { 2.0, -1.0, 0.0 },
                { 0.0, 1.0, 1.0 },
                { -1.0, 0.0, 0.0 },
                { 0.0, 2.0, -1.0 },
                { 1.0, 0.0, 1.0 },
                { 0.0, 1.0, 0.0 }
            });

            // Create the Blade. Let the library handle SVD orthonormalization.
            var blade = space.Subspace(basisMatrix, 1.0, false);
            Console.WriteLine($"Original Blade Dimension: {blade.SubspaceDimensions}"); // Expected: 3

            // 3. Compute the Metric Orthogonal Complement
            var dualBlade = blade.Complement();
            Console.WriteLine($"Complement Blade Dimension: {dualBlade.SubspaceDimensions}"); // Expected: 10 - 3 = 7

            // 4. Verify Orthogonality
            // In a non-Euclidean space, Q_A^T * M * Q_B must be ~ 0.
            var crossGram = blade.GetCrossGramMatrix(dualBlade);
            double orthogonalityError = crossGram.FrobeniusNorm();
            
            Console.WriteLine($"Cross-Gram Frobenius Norm (Error): {orthogonalityError:E2}");
            Console.WriteLine($"Are spaces strictly M-orthogonal? {blade.IsOrthogonalTo(dualBlade)}");
        }
    }
}
```

---

### **Sample 3: Large Dimension (100D) - Hyperbolic Frame Alignment**
**Domain:** Machine Learning / High-Dimensional Optimization
**Explanation:** High-dimensional indefinite spaces are used in ML for graph embeddings. This sample aligns two frames of 15 vectors in a 100-dimensional space with `GetOptimalFrameIsometryMatrix`, which finds the isometry of the metric that maps frame A as closely as possible to frame B. The method takes the metric polar factor of the cross matrix of the two frames.
**Expected Outcome:** A $100 \times 100$ matrix $R$ with $R^T M R = M$, and a relative residual of the size of the noise.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Demonstrates the Generalized Procrustes Problem in a 100D Pseudo-Riemannian space.
    /// Computes the optimal isometry mapping one frame to another.
    /// </summary>
    public class HighDimensionalAlignmentSample
    {
        public static void Execute()
        {
            int dim = 100;
            int subspaceDim = 15; // Aligning two 15-dimensional frames in 100D space

            // 1. Define a 100D Mixed Metric (e.g., 50 positive, 50 negative)
            var metricArray = new double[dim];
            for (int i = 0; i < dim; i++) metricArray[i] = i < 50 ? -1.0 : 1.0;
            var metricDiag = DenseVector.OfArray(metricArray);
            var space = CanonicalQuadraticSpace.Canonical(metricDiag);

            // 2. Generate Random Frame A (100 x 15)
            var frameA = DenseMatrix.CreateRandom(dim, subspaceDim, new Normal(0.0, 1.0));

            // 3. Create an exact isometry to generate Frame B, as the exponential of a small random generator.
            // A large boost would amplify the noise by about its norm.
            var generator = space.RandomBivectorIsometryGeneratorMatrix(new Random(1), -0.02, 0.02);
            var isometryMap = space.SimilitudeFromBivectorIsometryGeneratorMatrix(generator);
            var exactRotationMatrix = isometryMap.GetSimilarityMatrix();

            // Frame B is the image of Frame A, plus some noise
            var noise = DenseMatrix.CreateRandom(dim, subspaceDim, new Normal(0.0, 0.001));
            var frameB = (exactRotationMatrix * frameA) + noise;

            // 4. Solve the Generalized Procrustes Problem
            Console.WriteLine("Computing the 100D frame alignment...");
            var optimalIsometry = space.GetOptimalFrameIsometryMatrix(frameA, frameB);

            // 5. Verify the Isometry Property (R^T * M * R = M)
            bool isIsometry = space.IsIsometryMap(optimalIsometry);
            Console.WriteLine($"Did the algorithm produce a valid Isometry? {isIsometry}");

            // 6. Verify Alignment (Calculate Euclidean residual norm)
            var residual = (optimalIsometry * frameA - frameB).FrobeniusNorm() / frameB.FrobeniusNorm();
            Console.WriteLine($"Relative Alignment Residual: {residual:E2}");
        }
    }
}
```

---

### **Sample 4: Null-Vector Projection (3D)**
**Domain:** Relativity / Geometric Algebra
**Explanation:** In a Minkowski metric, light-like (null) vectors have a squared magnitude of zero. The projection on such a vector, $P = \frac{v \cdot n}{n \cdot n} n$, is not defined. The library uses the pseudo-inverse of the Gram matrix, so the projection on a null line is the zero vector. A plane that contains the null vector but is not degenerate has an ordinary projection.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Demonstrates the divergence of projecting onto a null vector in 3D Minkowski space,
    /// and the proper handling of light-like directions.
    /// </summary>
    public class NullVectorProjectionSample
    {
        public static void Execute()
        {
            // 1. Define 3D Minkowski Metric: diag(-1, 1, 1) (Time, X, Y)
            var metricDiag = DenseVector.OfArray(new[] { -1.0, 1.0, 1.0 });
            var space = CanonicalQuadraticSpace.Canonical(metricDiag);

            // 2. Define a Null Vector (Light-like: moving 1 light-second in 1 second)
            var nullVector = DenseVector.OfArray(new[] { 1.0, 1.0, 0.0 });
            
            // Prove it is a null vector (Norm Squared == 0)
            double normSquared = space.NormSquared(nullVector);
            Console.WriteLine($"Null Vector Norm Squared: {normSquared}"); // Expected: 0

            // 3. Define a Space-like Vector (e.g., pure spatial translation)
            var spaceLikeVector = DenseVector.OfArray(new[] { 0.0, 2.0, 1.0 });

            // 4. The Gram matrix of the null line is [0], and its pseudo-inverse is [0], so the projection is zero
            var projection = space.Vector(nullVector).ProjectVector(spaceLikeVector);
            Console.WriteLine($"Projection Norm: {projection.L2Norm()}"); // Expected: 0

            // 5. Create a non-degenerate 2-blade containing the null vector
            var timeVector = DenseVector.OfArray(new[] { 1.0, 0.0, 0.0 });
            var safePlane = space.Subspace(DenseMatrix.OfColumnVectors(nullVector, timeVector));
            
            var safeRejection = safePlane.RejectVector(spaceLikeVector);
            Console.WriteLine($"Squared Norm of the Rejection from the Plane containing Null Vector: {space.NormSquared(safeRejection):F4}");
        }
    }
}
```

---

### **Sample 5: Hyperbolic Angle / Rapidity Extraction (4D)**
**Domain:** Relativistic Kinematics
**Explanation:** In Euclidean space, the inner product relates to the cosine of the angle between vectors. In Minkowski space, the inner product of two time-like vectors relates to the hyperbolic cosine ($\cosh$) of the rapidity (hyperbolic angle). This sample computes the rapidity.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Extracts the rapidity (hyperbolic angle) between two moving observer frames in 4D.
    /// </summary>
    public class HyperbolicAngleSample
    {
        public static void Execute()
        {
            var metricDiag = DenseVector.OfArray(new[] { -1.0, 1.0, 1.0, 1.0 });
            var space = CanonicalQuadraticSpace.Canonical(metricDiag);

            // 1. Define Observer A (Stationary: moving purely through time)
            var observerA = DenseVector.OfArray(new[] { 1.0, 0.0, 0.0, 0.0 }); // M-Norm: -1

            // 2. Define Observer B (Moving at v = 0.6c along X)
            // Gamma factor = 1 / sqrt(1 - 0.6^2) = 1.25
            double gamma = 1.25;
            double velocity = 0.6;
            var observerB = DenseVector.OfArray(new[] { gamma, gamma * velocity, 0.0, 0.0 });

            // Verify both are unit time-like vectors (norm squared = -1)
            Console.WriteLine($"Observer A Norm^2: {space.NormSquared(observerA)}");
            Console.WriteLine($"Observer B Norm^2: {space.NormSquared(observerB)}");

            // 3. Compute Inner Product
            // a • b = -cosh(rapidity) for unit time-like vectors in (-+++) signature
            double innerProduct = space.InnerProduct(observerA, observerB);
            
            // 4. Extract Rapidity
            // rapidity = acosh(-innerProduct)
            double rapidity = Math.Acosh(-innerProduct);
            
            Console.WriteLine($"Inner Product: {innerProduct:F4}");
            Console.WriteLine($"Extracted Rapidity: {rapidity:F4}"); // Expected: ~0.693
            Console.WriteLine($"Calculated Velocity v = tanh(rapidity): {Math.Tanh(rapidity):F4}c");
        }
    }
}
```

---

### **Sample 6: Lorentz Group Eigenspaces (4D)**
**Domain:** Electrodynamics
**Explanation:** The electromagnetic field is a bivector (an antisymmetric rank-2 tensor) in 4D spacetime. As a linear map, it has invariant subspaces for its electric and magnetic parts. The magnetic part gives a space-like plane with an imaginary eigenvalue pair. The electric part acts in a time-like plane, which splits into two null lines with real eigenvalues of opposite sign.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Computes the invariant eigenspaces of a 4D Maxwell/Electromagnetic Field Tensor.
    /// </summary>
    public class LorentzEigenspacesSample
    {
        public static void Execute()
        {
            var metricDiag = DenseVector.OfArray(new[] { -1.0, 1.0, 1.0, 1.0 });
            var space = CanonicalQuadraticSpace.Canonical(metricDiag);

            // 1. Define Electromagnetic Bivector (Maxwell Tensor)
            // Ex = 2.0, Ey = 0.0, Ez = 0.0 (Pure electric field along X)
            // Bx = 0.0, By = 1.0, Bz = 0.0 (Pure magnetic field along Y)
            var maxwellTensor = DenseMatrix.OfArray(new[,]
            {
                {  0.0,  2.0,  0.0,  0.0 }, // t
                {  2.0,  0.0,  0.0,  0.0 }, // x
                {  0.0,  0.0,  0.0,  1.0 }, // y
                {  0.0,  0.0, -1.0,  0.0 }  // z
            });

            // 2. Extract Invariant Eigenspaces
            // The keys are the eigenvalues; a complex pair has one entry, with a two-dimensional subspace.
            Console.WriteLine("Extracting Invariant Eigenspaces (Schur Decomposition)...");
            var eigenspaces = space.GetInvariantEigenspaces(maxwellTensor);

            // 3. Iterate and classify planes
            foreach (var (eigenvalue, subspace) in eigenspaces)
            {
                // The signs of the eigenvalues of the metric Gram matrix give the signature of the subspace
                var gramEigenvalues = subspace.GetCrossGramMatrix(subspace).Evd().EigenValues.Select(z => z.Real).ToArray();
                int positive = gramEigenvalues.Count(x => x > space.Tolerances.Geometric);
                int negative = gramEigenvalues.Count(x => x < -space.Tolerances.Geometric);

                Console.WriteLine($"\nEigenvalue {eigenvalue}: Invariant Subspace of Dimension {subspace.SubspaceDimensions}");
                Console.WriteLine($"Signature: {positive} positive, {negative} negative");

                if (positive == 0 && negative == 0)
                    Console.WriteLine("Classification: Null Direction (one of the two null lines of the electric plane)");
                else if (negative == 0)
                    Console.WriteLine("Classification: Space-like Plane (Magnetic)");
                else
                    Console.WriteLine("Classification: Time-like Subspace");
            }
        }
    }
}
```

---

### **Sample 7: Spacetime Reflections (4D)**
**Domain:** Quantum Mechanics / Symmetries
**Explanation:** Parity ($P$) reflects all spatial coordinates, while Time Reversal ($T$) reflects the time coordinate. In Geometric Algebra, this is executed by reflecting a vector across hyperplanes defined by orthogonal normal vectors.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Demonstrates Parity (P) and Time Reversal (T) symmetries using hyperplane reflections.
    /// </summary>
    public class SpacetimeReflectionsSample
    {
        public static void Execute()
        {
            var metricDiag = DenseVector.OfArray(new[] { -1.0, 1.0, 1.0, 1.0 });
            var space = CanonicalQuadraticSpace.Canonical(metricDiag);

            // 1. Define an arbitrary event vector
            var eventVector = DenseVector.OfArray(new[] { 5.0, 1.0, -2.0, 3.0 });
            Console.WriteLine($"Original Event: {eventVector}");

            // 2. Time Reversal (T)
            // Reflect across the purely spatial 3D hyperplane (normal is the time axis)
            var timeAxisNormal = DenseVector.OfArray(new[] { 1.0, 0.0, 0.0, 0.0 });
            var timeReflectionMap = space.Similitude(timeAxisNormal.ToColumnMatrix());
            
            var tReversedEvent = timeReflectionMap.MapVector(eventVector);
            Console.WriteLine($"T-Reversed Event: {tReversedEvent}"); 
            // Expected: -5.0, 1.0, -2.0, 3.0

            // 3. Parity Inversion (P)
            // Reflecting across all three spatial axes sequentially (or reflecting across the time axis hyperplane)
            var pReversedEvent = DenseVector.OfArray(eventVector.ToArray());
            for (int i = 1; i <= 3; i++)
            {
                var spatialNormal = DenseVector.Create(4, 0.0);
                spatialNormal[i] = 1.0;
                var spatialReflection = space.Similitude(spatialNormal.ToColumnMatrix());
                pReversedEvent = DenseVector.OfVector(spatialReflection.MapVector(pReversedEvent));
            }
            
            Console.WriteLine($"P-Reversed Event: {pReversedEvent}");
            // Expected: 5.0, -1.0, 2.0, -3.0
            
            // 4. PT Symmetry check
            var ptReversedEvent = timeReflectionMap.MapVector(pReversedEvent);
            Console.WriteLine($"PT-Reversed Event: {ptReversedEvent}");
            // Expected: -5.0, -1.0, 2.0, -3.0
        }
    }
}
```

---

### **Sample 8: Degenerate Metric Handling (5D)**
**Domain:** Classical Mechanics / Galilean Spacetime
**Explanation:** A Galilean metric has an absolute time dimension with the metric component $0$. The metric matrix has no inverse, but a subspace that does not meet the time axis still has a reciprocal basis. This sample computes it and checks its definition.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Demonstrates handling of a degenerate metric (Galilean spacetime) using pseudo-inverses.
    /// </summary>
    public class DegenerateMetricSample
    {
        public static void Execute()
        {
            // 1. Define 5D Galilean Metric: diag(0, 1, 1, 1, 1) (Absolute Time, X, Y, Z, W)
            var metricDiag = DenseVector.OfArray(new[] { 0.0, 1.0, 1.0, 1.0, 1.0 });
            var space = CanonicalQuadraticSpace.Canonical(metricDiag);

            // 2. Verify Degeneracy
            Console.WriteLine($"Is Space Degenerate? {space.IsDegenerate}"); // Expected: True

            // 3. Define a Blade spanning time and a spatial dimension
            var basis = DenseMatrix.OfArray(new[,]
            {
                { 1.0, 0.0 }, // Time
                { 1.0, 1.0 }, // X
                { 0.0, 1.0 }, // Y
                { 0.0, 0.0 }, // Z
                { 0.0, 0.0 }  // W
            });
            var blade = space.Subspace(basis);

            // 4. Compute Reciprocal Basis
            // The Gram matrix of this blade is regular, although the metric is degenerate. For a blade that contains
            // the time axis, the pseudo-inverse is used.
            var reciprocalBasis = blade.GetReciprocalBasis();

            // 5. Verify Reciprocity: the matrix of the inner products <b_i, r_j> is the identity
            var crossGram = blade.GetBasisMatrix().Transpose() * space.GetMetricMatrix() * reciprocalBasis;
            Console.WriteLine("Inner products of the basis and the reciprocal basis:");
            for (int i = 0; i < crossGram.RowCount; i++)
            {
                for (int j = 0; j < crossGram.ColumnCount; j++)
                {
                    Console.Write($"{crossGram[i, j],6:F2} ");
                }
                Console.WriteLine();
            }
        }
    }
}
```

### **Sample 9: Conformal Sphere Intersections (6D)**
**Domain:** Computational Geometry / Conformal Geometric Algebra (CGA)
**Explanation:** A sphere of the $n$-dimensional Euclidean space is a blade of grade $n+1$ in the $(n+2)$-dimensional conformal space, and the intersection of two such blades is computed by `Meet`. This sample shows the subspace operation on two 4-blades of a 6D space with two negative directions. To encode and decode real spheres and circles, use `CanonicalCGaGeometricSpace`.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Demonstrates the intersection of two spheres represented as 4-blades in 6D CGA.
    /// </summary>
    public class ConformalSphereIntersectionSample
    {
        public static void Execute()
        {
            // 1. Define 6D Metric: diag(-1, 1, 1, 1, 1, -1)
            var metricDiag = DenseVector.OfArray(new[] { -1.0, 1.0, 1.0, 1.0, 1.0, -1.0 });
            var space = CanonicalQuadraticSpace.Canonical(metricDiag);

            // 2. Define Sphere A (4-Blade)
            var basisA = DenseMatrix.OfArray(new[,]
            {
                { 1.0, 0.0, 0.0, 0.5 },
                { 0.0, 1.0, 0.0, 0.0 },
                { 0.0, 0.0, 1.0, 0.0 },
                { 0.5, 0.0, 0.0, 1.0 },
                { 0.0, 1.0, 0.5, 0.0 },
                { 0.0, 0.0, 0.0, 1.0 }
            });
            var sphereA = space.Subspace(basisA, 1.0, false);

            // 3. Define Sphere B (4-Blade) - slightly offset
            var basisB = DenseMatrix.OfArray(new[,]
            {
                { 1.0, 0.0, 0.0, -0.5 },
                { 0.0, 1.0, 0.0, 0.5 },
                { 0.0, 0.0, 1.0, 0.0 },
                { -0.5, 0.0, 0.0, 1.0 },
                { 0.0, 1.0, -0.5, 0.0 },
                { 0.0, 0.0, 0.0, 1.0 }
            });
            var sphereB = space.Subspace(basisB, 1.0, false);

            // 4. Compute the Intersection (Meet)
            // The intersection of two generic 4-dimensional subspaces in 6D is a 2-dimensional subspace.
                        Console.WriteLine("Computing Subspace Intersection (Meet)...");
            var intersectionCircle = sphereA.Meet(sphereB);

            Console.WriteLine($"Sphere A Dimension: {sphereA.SubspaceDimensions}");
            Console.WriteLine($"Sphere B Dimension: {sphereB.SubspaceDimensions}");
            Console.WriteLine($"Intersection Dimension: {intersectionCircle.SubspaceDimensions}"); // Expected: 2
        }
    }
}
```

---

### **Sample 10: Symmetric Inner Product Contractions (8D)**
**Domain:** Tensor Calculus / High-Dimensional Algebra
**Explanation:** The left contraction (or symmetric inner product of blades) reduces the grade of a multi-vector. Contracting a 5-blade by a 2-blade in an 8D indefinite space yields a 3-blade, demonstrating metric-aware volume contraction.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Demonstrates blade contraction with the symmetric inner product of the metric in 8D.
    /// </summary>
    public class BladeContractionSample
    {
        public static void Execute()
        {
            var metricDiag = DenseVector.OfArray(new[] { -1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0 });
            var space = CanonicalQuadraticSpace.Canonical(metricDiag);

            // 1. Create a random 5-Blade
            var basis5 = DenseMatrix.CreateRandom(8, 5, new Normal(0.0, 1.0));
            var blade5 = space.Subspace(basis5);

            // 2. Create a random 2-Blade
            var basis2 = DenseMatrix.CreateRandom(8, 2, new Normal(0.0, 1.0));
            var blade2 = space.Subspace(basis2);

            // 3. Perform Contraction: blade2 L-contract blade5 -> 3-Blade
            Console.WriteLine($"Contracting a {blade5.SubspaceDimensions}-Blade by a {blade2.SubspaceDimensions}-Blade...");
            var contractedBlade = blade2.SymmetricInnerProduct(blade5);

            Console.WriteLine($"Resulting Subspace Dimension: {contractedBlade.SubspaceDimensions}"); // Expected: 3
            
            // 4. Verify metric weight tracking
            Console.WriteLine($"Original 5-Blade Volume Squared: {blade5.MagnitudeSquared():E4}");
            Console.WriteLine($"Contracted 3-Blade Volume Squared: {contractedBlade.MagnitudeSquared():E4}");
        }
    }
}
```

---

### **Sample 11: Subspace Decompositions (10D)**
**Domain:** Signal Processing / Component Analysis
**Explanation:** This decomposes a random vector strictly into a component that lies purely within a given subspace (projection) and a component that is strictly metric-orthogonal to it (rejection), validating that $v = v_{proj} + v_{rej}$.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Demonstrates decomposing a 10D vector into metric-orthogonal components 
    /// relative to a 4-dimensional subspace.
    /// </summary>
    public class SubspaceDecompositionSample
    {
        public static void Execute()
        {
            var metricDiag = DenseVector.OfArray(new[] { -1.0, -1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0, 1.0 });
            var space = CanonicalQuadraticSpace.Canonical(metricDiag);

            // 1. Create a 4-Blade (Subspace)
            var subspaceBasis = DenseMatrix.CreateRandom(10, 4, new Normal(0.0, 1.0));
            var subspace = space.Subspace(subspaceBasis);

            // 2. Create an arbitrary target vector
            var targetVector = DenseVector.CreateRandom(10, new Normal(0.0, 1.0));

            // 3. Decompose via Projection and Rejection
            Console.WriteLine("Decomposing vector into parallel and orthogonal components...");
            var projection = subspace.ProjectVector(targetVector);
            var rejection = subspace.RejectVector(targetVector);

            // 4. Validate Reconstruction: v_proj + v_rej == v
            var reconstructedVector = projection + rejection;
            double reconstructionError = (targetVector - reconstructedVector).L2Norm();
            Console.WriteLine($"Reconstruction Error (L2 Norm): {reconstructionError:E2}"); // Expected: ~0

            // 5. Validate Metric Orthogonality: v_proj • v_rej == 0
            double orthogonalityCheck = space.InnerProduct(projection, rejection);
            Console.WriteLine($"Orthogonality Check (Metric Inner Product): {orthogonalityCheck:E2}"); // Expected: ~0
        }
    }
}
```

---

### **Sample 12: Isotropy Group Generation (12D)**
**Domain:** Lie Theory / Quantum Information
**Explanation:** Generates a random isometry of a split metric and maps an isotropic subspace, where all vectors have length $0$. The image is in general another subspace, but it is isotropic too, because an isometry keeps every inner product.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Demonstrates that an isometry maps an isotropic subspace (null-blade) to an isotropic
    /// subspace in 12D.
    /// </summary>
    public class IsotropyGroupSample
    {
        public static void Execute()
        {
            // 1. 12D Metric: 6 negative, 6 positive
            var metricArray = new double[12];
            for(int i = 0; i < 12; i++) metricArray[i] = i < 6 ? -1.0 : 1.0;
            var space = CanonicalQuadraticSpace.Canonical(DenseVector.OfArray(metricArray));

            // 2. Create a Null 2-Blade (Isotropic Subspace)
            // e1 (norm -1) + e7 (norm 1) = null vector
            // e2 (norm -1) + e8 (norm 1) = null vector
            var nullBasis = DenseMatrix.Create(12, 2, 0.0);
            nullBasis[0, 0] = 1.0; nullBasis[6, 0] = 1.0; 
            nullBasis[1, 1] = 1.0; nullBasis[7, 1] = 1.0;
            var nullBlade = space.Subspace(nullBasis);

            // 3. Generate a metric-preserving rotation (Isometry)
            var random = DenseMatrix.CreateRandom(12, 12, new Normal(0.0, 0.5));
            // The generator B must satisfy B^T M + M B = 0, so take the metric-skew part of a random matrix
            var m = space.GetMetricMatrix();
            var bivector = 0.5 * (random - m.Inverse() * random.Transpose() * m);
            
            var similarityMap = space.SimilitudeFromBivectorIsometryGeneratorMatrix(bivector);

            // 4. Map the Null Subspace
            Console.WriteLine("Mapping Isotropic Subspace through Similarity Map...");
            var mappedBlade = similarityMap.MapSubspace(nullBlade);

            // 5. An isometry keeps every inner product, so the Gram matrix of the mapped blade is still zero.
            // The mapped blade is a different null blade in general.
            var gram = mappedBlade.GetCrossGramMatrix(mappedBlade);
            Console.WriteLine($"Gram Matrix Norm of the Mapped Subspace: {gram.FrobeniusNorm():E2}"); // Expected: ~0
        }
    }
}
```

---

### **Sample 13: Subspace Join/Hull (15D)**
**Domain:** Computational Geometry / High-Dimensional Data Structures
**Explanation:** Takes three disconnected 2-blades (planes) and uses the `Join` operation sequentially to compute the smallest enveloping subspace that contains all of them.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Computes the minimal enveloping subspace (Join) of multiple disjoint blades in 15D.
    /// </summary>
    public class SubspaceJoinSample
    {
        public static void Execute()
        {
            var space = CanonicalQuadraticSpace.Canonical(
                DenseVector.Create(15, i => i % 2 == 0 ? 1.0 : -1.0)); // Alternating metric

            // 1. Create three separate 2-Blades in general position
            var blade1 = space.Subspace(DenseMatrix.CreateRandom(15, 2, new Normal(0.0, 1.0)));
            var blade2 = space.Subspace(DenseMatrix.CreateRandom(15, 2, new Normal(0.0, 1.0)));
            var blade3 = space.Subspace(DenseMatrix.CreateRandom(15, 2, new Normal(0.0, 1.0)));

            Console.WriteLine($"Initial Dimensions - Blade1: {blade1.SubspaceDimensions}, Blade2: {blade2.SubspaceDimensions}, Blade3: {blade3.SubspaceDimensions}");

            // 2. Sequential Join (Hull)
            Console.WriteLine("Computing Enveloping Subspace (Join)...");
            var hull12 = blade1.Join(blade2);
            Console.WriteLine($"Join(Blade1, Blade2) Dimension: {hull12.SubspaceDimensions}"); // Expected: 4

            var completeHull = hull12.Join(blade3);
            Console.WriteLine($"Join(Hull12, Blade3) Dimension: {completeHull.SubspaceDimensions}"); // Expected: 6

            // 3. Verification
            // If completeHull contains blade1, rejecting completeHull against blade1 should leave 0.
            var rejectionTest = completeHull.RejectVector(blade1.GetBasisMatrix().Column(0));
            Console.WriteLine($"Rejection Error (Vector 1 from Complete Hull): {rejectionTest.L2Norm():E2}"); // Expected: ~0
        }
    }
}
```

---

### **Sample 14: Geodesic Distance on the Grassmannian (20D)**
**Domain:** Machine Learning / Differential Geometry
**Explanation:** Computes the principal angles between two subspaces, and from them the geodesic distance on the Grassmann manifold. `GetGeodesicDistance` returns the root mean square of the angles; the usual geodesic distance is the square root of the sum of their squares.

```csharp
using System;
using System.Linq;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Calculates the geodesic distance between two 5-dimensional subspaces in 20D space
    /// using principal angles on the Grassmannian manifold.
    /// </summary>
    public class GrassmannianGeodesicSample
    {
        public static void Execute()
        {
            var metricDiag = DenseVector.Create(20, i => i < 10 ? 1.0 : -1.0);
            var space = CanonicalQuadraticSpace.Canonical(metricDiag);

            // 1. Create a 5-Blade
            var basisA = DenseMatrix.CreateRandom(20, 5, new Normal(0.0, 1.0));
            var bladeA = space.Subspace(basisA);

            // 2. Create a perturbed version of Blade A (adds topological drift)
            var noise = DenseMatrix.CreateRandom(20, 5, new Normal(0.0, 0.1)); // 10% noise
            var bladeB = space.Subspace(basisA + noise);

            // 3. Compute Principal Angles
            Console.WriteLine("Computing Principal Angles between subspaces...");
            var principalAngles = bladeA.GetPrincipalAngles(bladeB);

            Console.WriteLine("Angles (Radians): " + string.Join(", ", principalAngles.Select(a => $"{a:F4}")));

            // 4. Calculate Geodesic Distance (L2 norm of principal angles)
            double geodesicDistance = Math.Sqrt(principalAngles.Sum(angle => angle * angle));
            Console.WriteLine($"\nGrassmannian Geodesic Distance: {geodesicDistance:F4}");
            Console.WriteLine($"RMS of the Principal Angles: {bladeA.GetGeodesicDistance(bladeB):F4}");
        }
    }
}
```

### **Sample 15: High-Dimensional Dualities (100D)**
**Domain:** String Theory / High-Energy Physics
**Explanation:** The direct sum of a non-degenerate 50-blade and its metric orthogonal complement is the whole space, so its grade is that of the pseudoscalar.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Demonstrates high-dimensional duality by proving that a blade and its 
    /// orthogonal complement span the 100D Pseudoscalar.
    /// </summary>
    public class HighDimensionalDualitySample
    {
        public static void Execute()
        {
            // 1. Define 100D Split-Signature Metric: 50 positive, 50 negative
            var metricArray = new double[100];
            for(int i = 0; i < 100; i++) metricArray[i] = i < 50 ? 1.0 : -1.0;
            var space = CanonicalQuadraticSpace.Canonical(DenseVector.OfArray(metricArray));

            // 2. Create a Random 50-Blade
            var basisA = DenseMatrix.CreateRandom(100, 50, new Normal(0.0, 1.0));
            var blade = space.Subspace(basisA);

            // 3. Compute the Orthogonal Complement
            Console.WriteLine("Computing Orthogonal Complement (Dual)...");
            var dualBlade = blade.Complement();
            
            Console.WriteLine($"Original Blade Dimension: {blade.SubspaceDimensions}");
            Console.WriteLine($"Dual Blade Dimension: {dualBlade.SubspaceDimensions}");

            // 4. Compute Direct Sum
            Console.WriteLine("Computing Direct Sum of Blade and its Dual...");
            var directSumSubspace = blade.DirectSum(dualBlade);

            // 5. Verify it generates the Pseudoscalar (the entire 100D space)
            var pseudoScalar = space.Pseudoscalar();
            
            bool spansEntireSpace = directSumSubspace.SubspaceDimensions == pseudoScalar.SubspaceDimensions;
            Console.WriteLine($"Does Direct Sum span the entire 100D space? {spansEntireSpace}");
            Console.WriteLine($"Direct Sum Dimensions: {directSumSubspace.SubspaceDimensions}"); // Expected: 100
        }
    }
}
```

---

### **Sample 16: Coordinate Transformations (200D)**
**Domain:** Manifold Learning / Dimensionality Reduction
**Explanation:** Maps data residing on a low-dimensional manifold (a 10-blade) within a massive 200D space into its compressed local coordinate system, and reconstructs the world coordinates.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Demonstrates efficient local-to-world coordinate transformations for dimensionality 
    /// reduction in a 200D pseudo-Riemannian space.
    /// </summary>
    public class CoordinateTransformationSample
    {
        public static void Execute()
        {
            var metricDiag = DenseVector.Create(200, i => i % 3 == 0 ? -1.0 : 1.0); // Mixed metric
            var space = CanonicalQuadraticSpace.Canonical(metricDiag);

            // 1. Define the Latent Manifold (a 10-Blade in 200D)
            var basis = DenseMatrix.CreateRandom(200, 10, new Normal(0.0, 1.0));
            var latentManifold = space.Subspace(basis);

            // 2. Create a "World" Vector that strictly lies on this 10-Blade
            var localCoefficients = DenseVector.CreateRandom(10, new Normal(0.0, 5.0));
            var worldVector = latentManifold.GetBasisMatrix() * localCoefficients;
            
            Console.WriteLine($"Original World Vector Dimension: {worldVector.Count}");

            // 3. Compress: World -> Local Coordinates (Dimensionality Reduction)
            Console.WriteLine("Compressing 200D vector to 10D local coordinates...");
            var compressedCoordinates = latentManifold.ToLocalCoordinates(worldVector);
            
            Console.WriteLine($"Compressed Vector Dimension: {compressedCoordinates.Count}"); // Expected: 10

            // 4. Decompress: Local -> World Coordinates
            Console.WriteLine("Reconstructing 200D world coordinates...");
            var reconstructedVector = latentManifold.ToWorldCoordinates(compressedCoordinates);

            // 5. Verify Metric Preservation
            double error = space.DistanceSquared(worldVector, reconstructedVector);
            Console.WriteLine($"Reconstruction Error (Metric Distance Squared): {Math.Abs(error):E2}");
        }
    }
}
```

---

### **Sample 17: Constrained Least Squares in Hyperbolic Space (500D)**
**Domain:** Optimization / Big Data
**Explanation:** Finds the vector $x$ of a 50-dimensional subspace whose residual to a 500D target vector is orthogonal to the subspace. In an indefinite metric this is a stationary point of the squared metric distance, not a minimum. For the least squares solution of a linear system in a subspace, use `SolveConstrainedLeastSquares`.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Solves a constrained least squares problem in 500D hyperbolic space via Subspace Projection.
    /// </summary>
    public class ConstrainedLeastSquaresSample
    {
        public static void Execute()
        {
            var metricDiag = DenseVector.Create(500, i => i < 250 ? -1.0 : 1.0); 
            var space = CanonicalQuadraticSpace.Canonical(metricDiag);

            // 1. Define the Constraint Subspace (50-Blade)
            var basis = DenseMatrix.CreateRandom(500, 50, new Normal(0.0, 1.0));
            var constraintSubspace = space.Subspace(basis);

            // 2. Define the Target Vector (Noisy data point in 500D)
            var targetVector = DenseVector.CreateRandom(500, new Normal(0.0, 10.0));

            // 3. Solve Constrained Least Squares (Optimal Projection)
            // The residual of the orthogonal projection is orthogonal to the subspace.
            Console.WriteLine("Solving Constrained Least Squares (500D)...");
            var optimalVector = constraintSubspace.ProjectVector(targetVector);

            // 4. Verify the constraint
            // Ensure the optimal vector resides strictly within the 50D subspace
            var residualFromSubspace = constraintSubspace.RejectVector(optimalVector);
            Console.WriteLine($"Constraint Violation Error: {residualFromSubspace.L2Norm():E2}"); // Expected: ~0

            // 5. Verify Optimality
            // The residual (Target - Optimal) must be strictly M-orthogonal to the constraint subspace
            var residual = targetVector - optimalVector;
            var innerProductCheck = space.InnerProduct(residual, optimalVector);
            Console.WriteLine($"Optimality Check (Metric Orthogonality of Residual): {innerProductCheck:E2}");
        }
    }
}
```

---

### **Sample 18: Similarity Ratio Estimation (500D)**
**Domain:** Computer Vision / Rigid Body Dynamics
**Explanation:** Takes a similarity matrix (an isometry multiplied by a scale $s$) in a 500D space and finds the scale. `GetSimilarityMapRatio` returns the residual of $T^T M T = \sigma M$, with $\sigma = s^2$ as an out parameter.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Extracts the unknown uniform scaling factor from a massive 500D Similarity Transformation.
    /// </summary>
    public class SimilarityRatioEstimationSample
    {
        public static void Execute()
        {
            var space = CanonicalQuadraticSpace.Canonical(DenseVector.Create(500, 1.0));

            // 1. Generate a valid 500D Isometry (Rotation/Reflection)
            var normalVectors = DenseMatrix.CreateRandom(500, 10, new Normal(0.0, 1.0));
            var baseIsometry = space.Similitude(normalVectors).GetSimilarityMatrix();

            // 2. Scale the Isometry to create a Similarity Matrix
            double appliedScaleFactor = 2.5;
            var similarityMatrix = baseIsometry * appliedScaleFactor;

            // 3. Extract the Similarity Ratio
            Console.WriteLine("Analyzing massive Similarity Matrix...");
            
            // The method returns the residual ‖TᵀMT − σM‖ and gives σ = s² as an out parameter.
            double residual = space.GetSimilarityMapRatio(similarityMatrix, out double sigma);
            double extractedScale = Math.Sqrt(sigma);
            Console.WriteLine($"Residual: {residual:E2}"); // Expected: ~0

            Console.WriteLine($"Applied Scale Factor: {appliedScaleFactor:F4}");
            Console.WriteLine($"Extracted Scale Factor: {extractedScale:F4}");
            Console.WriteLine($"Success? {Math.Abs(appliedScaleFactor - extractedScale) < space.Tolerances.Geometric}");
        }
    }
}
```

---

### **Sample 19: Cartan-Dieudonné Performance Test (1000D)**
**Domain:** Algorithm Benchmarking / Matrix Decomposition
**Explanation:** The Cartan-Dieudonné theorem states that every orthogonal transformation of an $N$-dimensional space is a product of at most $N$ reflections. This sample factors a 1000D orthogonal matrix and checks the number of reflections.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Benchmarks the Cartan-Dieudonne decomposition engine in a 1000D space.
    /// </summary>
    public class CartanDieudonneSample
    {
        public static void Execute()
        {
            int dimensions = 1000;
            var space = CanonicalQuadraticSpace.Canonical(DenseVector.Create(dimensions, 1.0));

            Console.WriteLine("Generating 1000D Dense Matrices. This may take a moment...");

            // 1. Generate a known Isometry via QR decomposition of a random matrix
            var randomMatrix = DenseMatrix.CreateRandom(dimensions, dimensions, new Normal(0.0, 1.0));
            var qr = randomMatrix.QR();
            var isometryMatrix = qr.Q; // Q is strictly orthogonal

            // 2. Feed to the Cartan-Dieudonne Engine
            Console.WriteLine("Executing Cartan-Dieudonne Decomposition...");
            var similarityMap = space.SimilitudeFromIsometryMatrix(isometryMatrix, 1.0);

            // 3. Analyze the generated Reflection Vectors
            int reflectionCount = similarityMap.Count;

            Console.WriteLine($"Decomposition Complete.");
            Console.WriteLine($"Number of Reflections generated: {reflectionCount}");
            
            // Theorem states reflection count must be <= N
            Console.WriteLine($"Does it satisfy Cartan-Dieudonne Theorem? {reflectionCount <= dimensions}");
        }
    }
}
```

---

### **Sample 20: Map Conjugation (1000D)**
**Domain:** High-Performance Computing / Map Updates
**Explanation:** Computes $H \circ T \circ H^{-1}$ where $T$ is a large similarity map and $H$ is a simple reflection, with the reflection normals only, without $1000 \times 1000$ matrix products.

```csharp
using System;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace GeometricAlgebraSamples
{
    /// <summary>
    /// Demonstrates high-performance map conjugation in 1000D avoiding dense matrix multiplication.
    /// </summary>
    public class MapConjugationSample
    {
        public static void Execute()
        {
            int dim = 1000;
            var space = CanonicalQuadraticSpace.Canonical(DenseVector.Create(dim, 1.0));

            // 1. Create a Base Similarity Map T (composed of, say, 5 random reflections)
            var baseNormals = DenseMatrix.CreateRandom(dim, 5, new Normal(0.0, 1.0));
            var mapT = space.Similitude(baseNormals, 2.0);

            // 2. Create a Reflection Map H
            var reflectionNormal = DenseVector.CreateRandom(dim, new Normal(0.0, 1.0));
            var mapH = space.Similitude(reflectionNormal.ToColumnMatrix());

            // 3. Perform Conjugation: H * T * H^-1
            Console.WriteLine("Conjugating Map T by Reflection H in 1000D...");
            
            // H∘T∘H⁻¹ is the product of the reflections of T with every normal mapped by H, so only the normals are
            // mapped, in place of three products of (1000x1000) matrices.
            var conjugatedMap = space.Similitude(mapH.MapColumnVectors(baseNormals), mapT.ScalingFactor);

            Console.WriteLine($"Original Map T - Reflection Generator Count: {mapT.Count}");
            Console.WriteLine($"Conjugated Map - Reflection Generator Count: {conjugatedMap.Count}"); // Expected: 5

            // 4. Compare with the composition H * T * H^-1, applied to a vector
            var vector = DenseVector.CreateRandom(dim, new Normal(0.0, 1.0));
            var expected = mapH.MapVector(mapT.MapVector(mapH.GetInverse().MapVector(vector)));
            var difference = (conjugatedMap.MapVector(vector) - expected).L2Norm() / expected.L2Norm();
            Console.WriteLine($"Relative difference: {difference:E2}"); // Expected: ~0
        }
    }
}
```

