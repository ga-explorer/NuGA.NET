# Symmetric metric samples

Twenty samples for `SylvesterQuadraticSpace`, which has a general symmetric metric matrix M. The space factors M once into an orthogonal frame and a diagonal metric (Sylvester's law of inertia), and works with definite, indefinite and degenerate metrics. Every sample compiles against the current API and was run.

The samples use these namespaces:

```csharp
using System;
using System.Linq;
using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET;
using NuGA.NET.QuadraticSpaces.Spaces;
```

`SylvesterQuadraticSpace.Sylvester(M)` derives its tolerances from the dimension. Overloads accept a zero tolerance or a `NumericalTolerances` object.

---

### **1. Physics: General Relativity (4D, Non-Diagonal, Indefinite Metric)**

**Domain:** Spacetime Physics (Small Dimension).
**Concept:** In General Relativity, the ADM formalism or a spacetime with a "shift" vector creates a non-diagonal, indefinite metric (Pseudo-Riemannian). Here, we simulate a 4D spacetime with a cross-term between time and one spatial dimension, and we calculate the generalized interval (distance) and optimal Lorentz boost (isometry) between two observer frames.

```csharp
public static void RelativityExample()
{
    // 1. Define a Non-Diagonal Indefinite Metric (Signature: -1, 1, 1, 1)
    // Includes a non-zero g_{01} cross-term representing a rotating frame or shift vector.
    var metricMatrix = DenseMatrix.OfArray(new double[,]
    {
        { -1.0,  0.5,  0.0,  0.0 }, // Time component with shift
        {  0.5,  1.0,  0.0,  0.0 }, // X component
        {  0.0,  0.0,  1.0,  0.0 }, // Y component
        {  0.0,  0.0,  0.0,  1.0 }  // Z component
    });

    // Initialize the Symmetric Bilinear Space
    var spacetime = SylvesterQuadraticSpace.Sylvester(metricMatrix);

    // 2. Define two spacetime events (vectors)
    var eventA = DenseVector.OfArray(new double[] { 1.0, 0.0, 0.0, 0.0 }); // Pure time translation
    var eventB = DenseVector.OfArray(new double[] { 3.0, 1.0, 0.0, 0.0 }); // Time and space translation

    // Calculate the spacetime interval ds^2 = (A-B)^T M (A-B)
    // DistanceSquared handles indefinite metrics properly (returns negative for timelike).
    double intervalSq = spacetime.DistanceSquared(eventA, eventB);
    bool isTimelike = intervalSq < 0;

    // 3. Frame Alignment (Optimal Isometry / Lorentz Boost)
    // Observer 1's frame basis (columns are vectors)
    var frame1 = DenseMatrix.OfArray(new double[,]
    {
        { 1, 0, 0 },
        { 0, 1, 0 },
        { 0, 0, 1 },
        { 0, 0, 0 }
    });

    // Observer 2's frame basis (shifted and boosted)
    var frame2 = DenseMatrix.OfArray(new double[,]
    {
        { 1.1, 0.1, 0 },
        { 0.1, 1.1, 0 },
        { 0.0, 0.0, 1 },
        { 0.0, 0.0, 0 }
    });

    // Compute the optimal Rotor (Isometry) mapping Frame 1 to Frame 2 under the spacetime metric.
    var lorentzTransformation = spacetime.GetOptimalFrameRotationMatrix(frame1, frame2);
    
    // Verify it is a valid spacetime isometry: A^T M A = M
    bool isIsometry = spacetime.IsIsometryMap(lorentzTransformation);

    Console.WriteLine($"intervalSq = {intervalSq}");
    Console.WriteLine($"isTimelike = {isTimelike}");
    Console.WriteLine($"isIsometry = {isIsometry}");
}
```
**Expected Outcome:** `DistanceSquared` returns $-1$, so `isTimelike` is `true`. The two frames are not related by an exact isometry, so `lorentzTransformation` is the best fit, and `isIsometry` is `true`.

---

### **2. Materials Science: Triclinic Crystallography (3D, Non-Diagonal, Positive Definite)**

**Domain:** Crystallography (Small Dimension).
**Concept:** A Triclinic crystal system has primitive vectors of unequal lengths and angles that are not 90°. The metric tensor $M$ is non-diagonal and contains the dot products of the lattice vectors: $M_{ij} = a_i \cdot a_j$.

```csharp
public static void CrystallographyExample()
{
    // Lattice parameters
    double a = 3.0, b = 4.0, c = 5.0;
    double alpha = 75 * Math.PI / 180; // Angle between b and c
    double beta = 80 * Math.PI / 180;  // Angle between a and c
    double gamma = 85 * Math.PI / 180; // Angle between a and b

    // 1. Define the Non-Diagonal Positive Definite Metric Tensor for the crystal
    var metricMatrix = DenseMatrix.OfArray(new double[,]
    {
        { a*a,             a*b*Math.Cos(gamma), a*c*Math.Cos(beta) },
        { a*b*Math.Cos(gamma), b*b,             b*c*Math.Cos(alpha) },
        { a*c*Math.Cos(beta),  b*c*Math.Cos(alpha), c*c }
    });

    var crystalSpace = SylvesterQuadraticSpace.Sylvester(metricMatrix);

    // 2. Define a crystal plane (Miller indices converted to real space basis)
    // We create a subspace (Blade) representing a 2D plane within the 3D crystal.
    var planeBasis = DenseMatrix.OfArray(new double[,]
    {
        { 1.0, 0.0 }, // Vector 1 on the plane
        { 0.0, 1.0 }, // Vector 2 on the plane
        { -0.5, 0.5 } 
    });

    var planeBlade = crystalSpace.Subspace(planeBasis, 1.0, assumeOrthonormal: false);

    // 3. Define an incoming force or ray vector
    var incomingVector = DenseVector.OfArray(new double[] { 0.0, 0.0, 1.0 });

    // 4. Decompose the vector into planar and normal components using Metric projections
    // Because the space is non-Euclidean, standard orthogonal projection fails. 
    // ProjectVector uses Q * (Q^T M Q)^-1 * Q^T M v
    var planarComponent = planeBlade.ProjectVector(incomingVector);
    
    // The rejection is the metric-orthogonal component (the true normal force)
    var normalComponent = planeBlade.RejectVector(incomingVector);

    // Verify Metric Orthogonality: v_planar^T * M * v_normal should be 0
    double orthogonalityCheck = crystalSpace.InnerProduct(planarComponent, normalComponent);

    Console.WriteLine($"orthogonalityCheck = {orthogonalityCheck}");
}
```
**Expected Outcome:** `crystalSpace.IsPositiveDefinite` is `true`. `ProjectVector` and `RejectVector` split the vector into a part in the plane and a part that is orthogonal to it in the crystal metric. `orthogonalityCheck` is zero to rounding error.

---

### **3. Machine Learning: Subspace Clustering with Mahalanobis Metric (20D, Non-Diagonal, Positive Definite)**

**Domain:** Data Science / Computer Vision (Large Dimension).
**Concept:** In high-dimensional datasets (e.g., facial recognition or gene expression), Euclidean distance is flawed because features are correlated. The Mahalanobis metric ($M = \Sigma^{-1}$, the inverse covariance matrix) creates a non-diagonal, symmetric positive definite metric. Here, we measure the geodesic distance between two principal component blades (subspaces).

```csharp
public static void MahalanobisSubspaceExample()
{
    int dims = 20;

    // 1. Generate a mock Inverse Covariance Matrix (Symmetric, Non-Diagonal, Positive Definite)
    var randomMatrix = DenseMatrix.CreateRandom(dims, dims, new Normal(0.0, 1.0, new Random(42)));
    // Create a symmetric positive definite matrix: A * A^T + alpha * I
    var inverseCovariance = randomMatrix * randomMatrix.Transpose() + DenseMatrix.CreateIdentity(dims) * 0.1;

    var statSpace = SylvesterQuadraticSpace.Sylvester(inverseCovariance);

    // 2. Define two distinct clusters, modeled as k-dimensional linear subspaces (Blades)
    // Cluster A spans 3 dimensions
    var clusterA_Basis = DenseMatrix.CreateRandom(dims, 3, new Normal(0.0, 1.0, new Random(100)));
    var bladeA = statSpace.Subspace(clusterA_Basis, 1.0, assumeOrthonormal: false);

    // Cluster B spans 3 dimensions
    var clusterB_Basis = DenseMatrix.CreateRandom(dims, 3, new Normal(0.0, 1.0, new Random(200)));
    var bladeB = statSpace.Subspace(clusterB_Basis, 1.0, assumeOrthonormal: false);

    // 3. Compute the Principal Angles and Geodesic Distance on the Grassmannian Manifold
    // GetGeodesicDistance returns the root mean square of the principal angles.
    double geodesicDistance = bladeA.GetGeodesicDistance(bladeB);
    
    // 4. Compute the Intersection (Meet) of the two statistical subspaces
    // Finds the shared feature space between the two clusters.
    var sharedFeatures = bladeA.Meet(bladeB);
    
    // 5. Compute the full similarity map (Isometry) that rotates Blade A towards Blade B
    // The similitude stores the map as a sequence of metric reflections.
    var rotationMatrix = statSpace.GetOptimalSubspaceRotationMatrix(bladeA.GetBasisMatrix(), bladeB.GetBasisMatrix());
    var similarityMap = statSpace.SimilitudeFromSimilarityMatrix(rotationMatrix);
    

    Console.WriteLine($"geodesicDistance = {geodesicDistance}");
    Console.WriteLine($"SubspaceDimensions = {sharedFeatures.SubspaceDimensions}");
    Console.WriteLine($"Count = {similarityMap.Count}");
}
```
**Expected Outcome:** `GetGeodesicDistance` returns the RMS of the principal angles between the two subspaces in the Mahalanobis metric. Two random 3D subspaces of a 20D space have only the zero vector in common, so `sharedFeatures` has the dimension 0. `similarityMap` maps vectors by its reflections, in O(n) operations for each of them.

### **4. Natural Language Processing: Semantic Subspace Projection (8D, Non-Diagonal, Positive Definite)**

**Domain:** Machine Learning / NLP (Medium Dimension).
**Concept:** In semantic embeddings, the standard Euclidean dot product often fails to capture the true correlation between features. By defining a symmetric, non-diagonal Mahalanobis metric based on corpus statistics, we can measure the true "semantic distance" and project a new concept onto a linear subspace of existing concepts (e.g., projecting "king" onto the subspace spanned by "man" and "royalty").

```csharp
public static void SemanticEmbeddingExample()
{
    int dims = 8;

    // 1. Define a Non-Diagonal Positive Definite Metric (Feature Covariance Inverse)
    // In practice, this is learned from data. Here we synthesize a strongly correlated metric.
    var baseMatrix = DenseMatrix.CreateRandom(dims, dims, new Normal(0.0, 1.0, new Random(123)));
    var metricMatrix = baseMatrix.TransposeThisAndMultiply(baseMatrix) + 
                       DenseMatrix.CreateIdentity(dims) * 0.05;

    var semanticSpace = SylvesterQuadraticSpace.Sylvester(metricMatrix);

    // 2. Define a semantic subspace (e.g., the concept of "Royalty" and "Gender")
    var conceptBasis = DenseMatrix.OfArray(new double[,]
    {
        { 1.0, 0.5 }, { 0.2, 0.1 }, { -0.5, 0.8 }, { 0.0, 0.0 },
        { 0.1, -0.1}, { 0.8, 0.2 }, {  0.4, 0.4 }, { 0.1, 0.9 }
    });
    
    // Create the blade representing the concept subspace
    var conceptBlade = semanticSpace.Subspace(conceptBasis, 1.0, assumeOrthonormal: false);

    // 3. A new word vector to evaluate (e.g., "Queen")
    var targetWord = DenseVector.OfArray(new double[] { 1.2, 0.3, 0.1, 0.0, 0.5, 0.7, 0.2, 1.0 });

    // 4. Find the closest approximation of the target word within the concept subspace
    // This utilizes the non-Euclidean projection logic: p = Q * (Q^T M Q)^-1 * Q^T M v
    var projectedWord = conceptBlade.ProjectVector(targetWord);

    // 5. Calculate the semantic residual (information in the target word NOT captured by the concepts)
    var residualWord = conceptBlade.RejectVector(targetWord);

    // The sum of the projection and rejection reconstructs the original vector
    var reconstructionError = (targetWord - (projectedWord + residualWord)).L2Norm();

    Console.WriteLine($"reconstructionError = {reconstructionError}");
}
```
**Expected Outcome:** `projectedWord` is the vector of the concept subspace that is nearest to the word in the metric. The projection and the rejection add up to the word, so `reconstructionError` is zero to rounding error.

---

### **5. High-Energy Physics: Clifford Algebra Reflection (100D, Non-Diagonal, Indefinite)**

**Domain:** Quantum Mechanics / String Theory (Large Dimension).
**Concept:** Physics beyond the standard model often relies on high-dimensional pseudo-Euclidean spaces (e.g., $E_{p,q}$ signatures). Here we generate a 100D indefinite space with a scrambled (non-diagonal) metric and perform a reflection in a 5D subspace. In an indefinite metric, the Gram matrix of a subspace can be ill-conditioned or singular even if its basis vectors are orthonormal in the Euclidean sense.

```csharp
public static void HighDimensionalIndefiniteExample()
{
    int dims = 100;

    // 1. Create a large Diagonal Indefinite Signature Matrix (e.g., 60 positive, 40 negative)
    var signature = new double[dims];
    for (int i = 0; i < dims; i++) signature[i] = i < 60 ? 1.0 : -1.0;
    var diagMetric = DenseMatrix.Build.Diagonal(signature);

    // 2. Scramble it to make it Non-Diagonal while preserving the signature
    // M' = Q * M * Q^T (where Q is an orthogonal matrix)
    var randomData = DenseMatrix.CreateRandom(dims, dims, new Normal(0.0, 1.0, new Random(999)));
    var q = randomData.Svd().U; // Extract orthogonal matrix from SVD
    var metricMatrix = q * diagMetric * q.Transpose();

    var quantumSpace = SylvesterQuadraticSpace.Sylvester(metricMatrix);

    // 3. Define a 5D Subspace (Blade) to act as a reflection mirror
    var mirrorBasis = DenseMatrix.CreateRandom(dims, 5, new Normal(0.0, 1.0, new Random(42)));
    var mirrorBlade = quantumSpace.Subspace(mirrorBasis, 1.0, assumeOrthonormal: false);

    // 4. Define an incident quantum state vector
    var incidentState = DenseVector.CreateRandom(dims, new Normal(0.0, 1.0, new Random(77)));

    // 5. Reflect the state in the 5D subspace
    // The reflection is 2*ProjectVector(v) - v up to a sign, and small singular values of the Gram matrix are cut off.
    var reflectedState = mirrorBlade.ReflectVector(incidentState);

    // 6. Verify Isometry: the metric length (norm squared) must be strictly conserved
    double originalLengthSq = quantumSpace.InnerProduct(incidentState, incidentState);
    double reflectedLengthSq = quantumSpace.InnerProduct(reflectedState, reflectedState);

    Console.WriteLine($"IsPositiveDefinite = {quantumSpace.IsPositiveDefinite}");
    Console.WriteLine($"originalLengthSq = {originalLengthSq}");
    Console.WriteLine($"reflectedLengthSq = {reflectedLengthSq}");
}
```
**Expected Outcome:** `IsPositiveDefinite` is `false`. `originalLengthSq` and `reflectedLengthSq` agree to rounding error, so the reflection keeps the inner product of the indefinite metric.

---

### **6. Hyperbolic Geometry: Light-Cone Null Vectors (2D, Non-Diagonal, Indefinite)**

**Domain:** Hyperbolic Geometry / Optics (Small Dimension).
**Concept:** In light-cone coordinates, the metric tensor is non-diagonal with zeros on the main diagonal: $M = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$. This creates a space where the basis vectors themselves are "null" (their length is zero), but they are not the zero vector.

```csharp
public static void NullVectorExample()
{
    // 1. Define Light-Cone Metric
    // Inner product <u, v> = u_1*v_2 + u_2*v_1
    var lightConeMetric = DenseMatrix.OfArray(new double[,]
    {
        { 0.0, 1.0 },
        { 1.0, 0.0 }
    });

    var nullSpace = SylvesterQuadraticSpace.Sylvester(lightConeMetric);

    // 2. Define two basis vectors 
    var e1 = DenseVector.OfArray(new double[] { 1.0, 0.0 });
    var e2 = DenseVector.OfArray(new double[] { 0.0, 1.0 });

    // 3. Check their norms
    // Both are 0 to rounding error, although the vectors are not zero.
    double normE1 = nullSpace.DistanceSquared(e1, DenseVector.Create(2, 0.0));
    double normE2 = nullSpace.DistanceSquared(e2, DenseVector.Create(2, 0.0));

    // 4. Create a 1D blade from a null vector
    var nullBladeBasis = DenseMatrix.OfArray(new double[,] { { 1.0 }, { 0.0 } });
    var nullBlade = nullSpace.Subspace(nullBladeBasis);

    // 5. Attempt to project a test vector onto the null blade
    var testVector = DenseVector.OfArray(new double[] { 5.0, 5.0 });
    
    // Because the Gram matrix of this blade is [0], its inverse is singular.
    // The pseudo-inverse of [0] is [0], so the projection is the zero vector.
    var projection = nullBlade.ProjectVector(testVector);

    Console.WriteLine($"normE1 = {normE1}");
    Console.WriteLine($"normE2 = {normE2}");
    Console.WriteLine($"L2Norm = {projection.L2Norm()}");
}
```
**Expected Outcome:** `normE1` and `normE2` are zero to rounding error. The projection on a null line is the zero vector, and no exception is thrown.

---

### **7. Robotics: Spatial Inertia and Kinetic Energy (6D, Non-Diagonal, Positive Definite)**

**Domain:** Rigid Body Dynamics / Robotics (Medium Dimension).
**Concept:** In spatial vector algebra (Plücker coordinates), a rigid body's velocity is a 6D twist (3 angular, 3 linear). The spatial inertia matrix $M$ is a 6x6 symmetric positive definite tensor. The inner product of a twist with itself under $M$ yields twice the kinetic energy: $2E_k = V^T M V$.

```csharp
public static void SpatialInertiaExample()
{
    // 1. Define a 6x6 Spatial Inertia Matrix for an asymmetric rigid body
    // Top-left 3x3: Rotational Inertia Tensor (Non-diagonal due to asymmetric mass distribution)
    // Bottom-right 3x3: Mass matrix (Diagonal: m * I)
    // Off-diagonals: Coupling due to center of mass offset
    var m = 10.0; // Mass
    var spatialInertia = DenseMatrix.OfArray(new double[,]
    {
        { 15.0,  -2.0,   1.5,   0.0, -1.0,  2.0 },
        { -2.0,  20.0,  -3.0,   1.0,  0.0, -0.5 },
        {  1.5,  -3.0,  25.0,  -2.0,  0.5,  0.0 },
        {  0.0,   1.0,  -2.0,     m,  0.0,  0.0 },
        { -1.0,   0.0,   0.5,   0.0,    m,  0.0 },
        {  2.0,  -0.5,   0.0,   0.0,  0.0,    m }
    });

    var dynamicsSpace = SylvesterQuadraticSpace.Sylvester(spatialInertia);

    // 2. Define a spatial velocity (Twist)
    // [wx, wy, wz, vx, vy, vz]
    var twistV = DenseVector.OfArray(new double[] { 1.0, 0.5, -0.2, 2.0, 0.0, -1.5 });

    // 3. Calculate Kinetic Energy under the metric
    // E_k = 0.5 * V^T * M * V
    double kineticEnergy = 0.5 * dynamicsSpace.InnerProduct(twistV, twistV);

    // 4. Constrain the motion using a mechanical joint
    // A planar joint allows 3 Degrees of Freedom (e.g., vx, vy, wz)
    var jointSubspaceBasis = DenseMatrix.OfArray(new double[,]
    {
        { 0.0, 0.0, 0.0 }, // wx
        { 0.0, 0.0, 0.0 }, // wy
        { 1.0, 0.0, 0.0 }, // wz
        { 0.0, 1.0, 0.0 }, // vx
        { 0.0, 0.0, 1.0 }, // vy
        { 0.0, 0.0, 0.0 }  // vz
    });

    var jointBlade = dynamicsSpace.Subspace(jointSubspaceBasis);

    // 5. Find the closest dynamically valid velocity within the joint constraint
    // This finds the velocity vector in the constrained space that minimizes the kinetic energy error.
    var constrainedTwist = jointBlade.ProjectVector(twistV);

    // 6. The rejection represents the constraint forces (spatial wrenches) required to enforce the joint
    var constraintWrench = dynamicsSpace.GetMetricWeightedVector(jointBlade.RejectVector(twistV));

    Console.WriteLine($"kineticEnergy = {kineticEnergy}");
    Console.WriteLine($"constrainedTwist = {constrainedTwist}");
    Console.WriteLine($"constraintWrench = {constraintWrench}");
}
```
**Expected Outcome:** `kineticEnergy` is positive, in joules. `constrainedTwist` is the joint velocity that is nearest to the twist in the metric of the kinetic energy, so the mass distribution affects it. `constraintWrench` is the residual velocity multiplied by the inertia matrix, and it has no component along the three joint directions.

### **8. Computer Graphics: 3D Projective Geometry (3D, Non-Diagonal, Degenerate Metric)**

**Domain:** 2D Graphics / Homogeneous Coordinates (Small Dimension).
**Concept:** In 2D projective geometry using homogeneous coordinates $(x, y, w)$, points at infinity have $w = 0$. By defining a degenerate metric tensor where the $w$-axis has no metric weight, we can create a space that measures strictly affine Euclidean distances while ignoring the projective scaling factor.

```csharp
public static void ProjectiveGeometryExample()
{
    // 1. Define a 3D Degenerate Metric for 2D Homogeneous Coordinates
    // The metric only measures the x and y components. The w component is nullified.
    var degenerateMetric = DenseMatrix.OfArray(new double[,]
    {
        { 1.0, 0.2, 0.0 }, // X-axis (with slight non-diagonal skew)
        { 0.2, 1.0, 0.0 }, // Y-axis
        { 0.0, 0.0, 0.0 }  // W-axis (Weight component is strictly 0)
    });

    var projectiveSpace = SylvesterQuadraticSpace.Sylvester(degenerateMetric);

    // 2. Define two points in homogeneous coordinates
    var pointA = DenseVector.OfArray(new double[] { 10.0, 5.0, 1.0 }); // Standard point
    var pointB = DenseVector.OfArray(new double[] { 15.0, 5.0, 2.0 }); // Point with different scale

    // 3. Measure Affine Distance
    // Because the metric zeros out the W-axis, this calculates the distance between 
    // the un-normalized affine coordinates under the skewed grid.
    double distanceSq = projectiveSpace.DistanceSquared(pointA, pointB);

    // 4. Create a Line (2D Subspace / Blade) from two points
    var lineBasis = DenseMatrix.OfArray(new double[,]
    {
        { 10.0, 15.0 },
        {  5.0,  5.0 },
        {  1.0,  2.0 }
    });
    
    // The metric Gram matrix of this blade is regular, because the line does not contain the w-axis.
    var lineBlade = projectiveSpace.Subspace(lineBasis, 1.0, assumeOrthonormal: false);
    
    // 5. Project a third point onto the line
    var pointC = DenseVector.OfArray(new double[] { 12.0, 8.0, 1.0 });
    var projectedPoint = lineBlade.ProjectVector(pointC);

    Console.WriteLine($"distanceSq = {distanceSq}");
    Console.WriteLine($"MetricGramRank = {lineBlade.MetricGramRank}");
    Console.WriteLine($"projectedPoint = {projectedPoint}");
}
```
**Expected Outcome:** `IsPositiveDefinite` is `false`. The line has a Gram matrix of rank 2. `projectedPoint` has the x and y coordinates of `pointC`, because the metric does not see the difference in w.

---

### **9. Audio Processing: Acoustic Feature Subspaces (12D, Non-Diagonal, Positive Definite)**

**Domain:** Signal Processing / Acoustic Fingerprinting (Medium Dimension).
**Concept:** When comparing audio samples, Mel-frequency cepstral coefficients (MFCCs) are highly correlated. We use a 12D non-diagonal symmetric metric (the inverse covariance of a specific audio genre) to compare an incoming audio snippet's feature subspace against a known acoustic model.

```csharp
public static void AcousticFeatureExample()
{
    int dims = 12;

    // 1. Synthesize a highly correlated 12D Metric Matrix (e.g., genre feature covariance inverse)
    var baseData = DenseMatrix.CreateRandom(dims, dims, new Normal(0.0, 1.0, new Random(555)));
    var genreMetric = baseData.TransposeThisAndMultiply(baseData) + 
                      DenseMatrix.CreateIdentity(dims) * 0.01; // Ensure strict positive definiteness

    var audioSpace = SylvesterQuadraticSpace.Sylvester(genreMetric);

    // 2. Define the target acoustic profile as a 4D feature subspace (Blade)
    var profileBasis = DenseMatrix.CreateRandom(dims, 4, new Normal(0.0, 1.0, new Random(101)));
    var profileBlade = audioSpace.Subspace(profileBasis, 1.0, assumeOrthonormal: false);

    // 3. Define an incoming audio sample's feature subspace (3D)
    var sampleBasis = DenseMatrix.CreateRandom(dims, 3, new Normal(0.0, 1.0, new Random(202)));
    var sampleBlade = audioSpace.Subspace(sampleBasis, 1.0, assumeOrthonormal: false);

    // 4. Extract Principal Angles
    // The principal angles tell us how closely the sample matches the profile under the 
    // specific non-Euclidean weighting of the genre's statistical distribution.
    var principalAngles = profileBlade.GetPrincipalAngles(sampleBlade).ToArray();

    // 5. Calculate Similarity Map
    // The optimal rotation maps the sample to its projection on the profile. Both have the dimension 3, as
    // GetOptimalSubspaceRotationMatrix requires.
    var targetBlade = profileBlade.ProjectSubspace(sampleBlade);
    var optimalRotation = audioSpace.GetOptimalSubspaceRotationMatrix(sampleBlade.GetBasisMatrix(), targetBlade.GetBasisMatrix());
    var similarityMap = audioSpace.SimilitudeFromSimilarityMatrix(optimalRotation);

    Console.WriteLine($"Length = {principalAngles.Length}");
    Console.WriteLine($"Count = {similarityMap.Count}");
}
```
**Expected Outcome:** `GetPrincipalAngles` returns 3 angles, the smaller of the two dimensions. `similarityMap` is the metric rotation that moves the sample subspace into the profile subspace.

---

### **10. Conformal Geometry: Sphere Intersections (50D, Non-Diagonal, Indefinite)**

**Domain:** Conformal Geometric Algebra / Advanced Robotics (Large Dimension).
**Concept:** In CGA, a space of $N$ dimensions is embedded in $N+2$ dimensions with a metric signature containing exactly one $+1$ and one $-1$ beyond the base metric. Here, we use a 50D conformal metric in a general basis, and compute the intersection (Meet) of two subspaces. To encode and decode real spheres, use `CanonicalCGaGeometricSpace` or `WittCGaGeometricSpace`.

```csharp
public static void ConformalGeometryExample()
{
    int dims = 50;

    // 1. Build a Conformal Metric Matrix
    // Base 48D space (Euclidean), plus two special conformal basis vectors (e_+, e_-)
    var signature = new double[dims];
    for (int i = 0; i < dims - 2; i++) signature[i] = 1.0; // Base space
    signature[dims - 2] = 1.0;  // Origin vector mapped
    signature[dims - 1] = -1.0; // Infinity vector mapped
    
    var diagMetric = DenseMatrix.Build.Diagonal(signature);

    // Scramble to create a non-diagonal Conformal Metric
    var randomizer = DenseMatrix.CreateRandom(dims, dims, new Normal(0.0, 1.0, new Random(333)));
    var q = randomizer.Svd().U;
    var conformalMetric = q * diagMetric * q.Transpose();

    var cgaSpace = SylvesterQuadraticSpace.Sylvester(conformalMetric);

    // 2. Define two subspaces of dimension 4 in the conformal space
    var sphere1Basis = DenseMatrix.CreateRandom(dims, 4, new Normal(0.0, 1.0, new Random(11)));
    var sphere1Blade = cgaSpace.Subspace(sphere1Basis, 1.0, assumeOrthonormal: false);

    var sphere2Basis = DenseMatrix.CreateRandom(dims, 4, new Normal(0.0, 1.0, new Random(22)));
    var sphere2Blade = cgaSpace.Subspace(sphere2Basis, 1.0, assumeOrthonormal: false);

    // 3. Intersect the two subspaces. Random 4D subspaces of a 50D space have only the zero vector in common.
    var intersectionCircle = sphere1Blade.Meet(sphere2Blade);

    // 4. Verify Reciprocal Frame Generation
    // Conformal algorithms rely heavily on the reciprocal metric frame.
    var reciprocalSphere = sphere1Blade.GetReciprocalSubspace();

    Console.WriteLine($"SubspaceDimensions = {intersectionCircle.SubspaceDimensions}");
    Console.WriteLine($"SubspaceDimensions = {reciprocalSphere.SubspaceDimensions}");
}
```
**Expected Outcome:** The intersection has the dimension 0. `GetReciprocalSubspace` returns a blade of grade 4. `GetReciprocalBasis` gives the reciprocal frame, with $\langle e^j, e_i \rangle_M = \delta^j_i$.

---

### **11. Cartography: Tissot's Indicatrix on a Map Projection (2D, Non-Diagonal, Positive Definite)**

**Domain:** Geography / Differential Geometry (Small Dimension).
**Concept:** When a 3D globe is projected onto a 2D map, distances and angles distort. The metric tensor at any specific coordinate on the map describes this distortion (a local Riemannian metric). We use a 2x2 non-diagonal metric to measure the "true" Earth distance of a vector drawn on the flat map.

```csharp
public static void CartographyExample()
{
    // 1. Local Map Metric Tensor (e.g., at a specific latitude/longitude on a Robinson projection)
    // Non-diagonal elements indicate angular shearing (non-conformal projection).
    var mapMetric = DenseMatrix.OfArray(new double[,]
    {
        { 1.21, -0.15 }, 
        { -0.15, 0.85 }
    });

    var mapSpace = SylvesterQuadraticSpace.Sylvester(mapMetric);

    // 2. Define a path drawn on the physical paper map (dx, dy in map units)
    var mapPath1 = DenseVector.OfArray(new double[] { 1.0, 0.5 });
    var mapPath2 = DenseVector.OfArray(new double[] { -0.5, 1.0 });

    // 3. Calculate true lengths and true angles on the Earth's surface
    // The metric tensor scales the map units back to geodesic physical units.
    double trueLength1 = Math.Sqrt(mapSpace.InnerProduct(mapPath1, mapPath1));
    
    // Calculate the metric-adjusted dot product to find the true angle
    double dotProduct = mapSpace.InnerProduct(mapPath1, mapPath2);
    double norms = trueLength1 * Math.Sqrt(mapSpace.InnerProduct(mapPath2, mapPath2));
    double trueAngle = Math.Acos(dotProduct / norms);

    // 4. Generate the metric coordinate transform (The Jacobian of the projection)
    // With the Cholesky factor M = L L^T, the matrix L^T maps map units to physical units, and its inverse maps the
    // unit circle to the Tissot ellipse.
    var distortionMatrix = mapSpace.GetMetricMatrix().Cholesky().Factor.Transpose();

    Console.WriteLine($"trueLength1 = {trueLength1}");
    Console.WriteLine($"trueAngle (degrees) = {trueAngle * 180 / Math.PI}");
}
```
**Expected Outcome:** `IsPositiveDefinite` is `true`. The angle on the map is 90°, and `trueAngle` is about 103°. `distortionMatrix` is the upper triangular matrix $L^T$ of the Cholesky decomposition $M = L L^T$.

---

### **12. Kaluza-Klein Theory: Compactified Dimensions (10D, Non-Diagonal, Indefinite)**

**Domain:** String Theory / Theoretical Physics (Medium Dimension).
**Concept:** In Kaluza-Klein and String extensions, our standard 4D spacetime is appended with tiny, wrapped, compactified spatial dimensions. We create a 10D space mixing a 4D Lorentzian metric with a 6D complex non-diagonal compact metric.

```csharp
public static void KaluzaKleinExample()
{
    int dims = 10;

    // 1. Construct the 10D Metric
    var mixedMetric = DenseMatrix.CreateIdentity(dims);
    mixedMetric[0, 0] = -1.0; // Time dimension

    // Inject a non-diagonal coupling in the 6 extra dimensions (modeling a Calabi-Yau manifold's local approximation)
    var compactData = DenseMatrix.CreateRandom(6, 6, new Normal(0.0, 1.0, new Random(888)));
    var compactMetric = compactData.TransposeThisAndMultiply(compactData);
    
    // Embed the 6D compact metric into the bottom-right of the 10D matrix
    mixedMetric.SetSubMatrix(4, 4, compactMetric);

    var stringSpace = SylvesterQuadraticSpace.Sylvester(mixedMetric);

    // 2. Define a high-dimensional particle trajectory (Vector)
    var particleVector = DenseVector.CreateRandom(dims, new Normal(0.0, 1.0, new Random(12)));

    // 3. Define the observable 4D Spacetime Subspace (Blade)
    // Basis vectors for purely the first 4 dimensions
    var observableBasis = DenseMatrix.CreateIdentity(dims).SubMatrix(0, dims, 0, 4);
    var observableSpacetime = stringSpace.Subspace(observableBasis);

    // 4. Separate the observable particle properties from the compactified ones
    // Projection extracts the vector's shadow in the macroscopic 4D universe.
    var observableShadow = observableSpacetime.ProjectVector(particleVector);

    // Rejection isolates the momentum trapped in the compactified extra dimensions.
    var hiddenMomentum = observableSpacetime.RejectVector(particleVector);

    // 5. Check structural integrity
    double observableLengthSq = stringSpace.DistanceSquared(observableShadow, DenseVector.Create(dims, 0.0));
    double hiddenLengthSq = stringSpace.DistanceSquared(hiddenMomentum, DenseVector.Create(dims, 0.0));

    Console.WriteLine($"observableLengthSq = {observableLengthSq}");
    Console.WriteLine($"hiddenLengthSq = {hiddenLengthSq}");
}
```
**Expected Outcome:** `observableShadow` has zeros in the indices 4 to 9, and `hiddenMomentum` has zeros in the indices 0 to 3, because the metric is block diagonal. The squared length of the observable part can be negative, because of the time dimension.

### **13. Machine Learning: Natural Gradient Descent on a Hessian Manifold (100D, Non-Diagonal, Positive Definite)**

**Domain:** Deep Learning / Advanced Optimization (Large Dimension).
**Concept:** In Natural Gradient Descent (NGD), the parameter space is treated as a curved Riemannian manifold. The metric tensor is the Fisher Information Matrix (or an empirical Hessian). A standard Euclidean gradient must be transformed by the inverse metric to find the true steepest descent direction. 

```csharp
public static void NaturalGradientExample()
{
    int dims = 100;

    // 1. Synthesize an Empirical Fisher Information Matrix (Symmetric, Positive Definite)
    // Represents the curvature of the loss landscape. Strongly non-diagonal due to parameter correlations.
    var gradients = DenseMatrix.CreateRandom(dims, dims, new Normal(0.0, 1.0, new Random(404)));
    var fisherMatrix = gradients.TransposeThisAndMultiply(gradients) + 
                       DenseMatrix.CreateIdentity(dims) * 1e-3; // Tikhonov regularization

    var parameterSpace = SylvesterQuadraticSpace.Sylvester(fisherMatrix);

    // 2. The standard Euclidean gradient computed via backpropagation
    var standardGradient = DenseVector.CreateRandom(dims, new Normal(0.0, 1.0, new Random(505)));

    // 3. Compute the Natural Gradient
    // Formula: v_nat = M^-1 * v_std
    // The space gives M^-1 directly.
    var mInv = parameterSpace.GetMetricMatrixInverse();
    var naturalGradient = mInv * standardGradient;

    // 4. Measure the functional magnitude of the update
    // The true step size in the distribution space is measured under the Fisher metric:
    // ds^2 = v_nat^T * M * v_nat
    double naturalStepSize = Math.Sqrt(parameterSpace.DistanceSquared(naturalGradient, DenseVector.Create(dims, 0.0)));

    // 5. Define a constraint surface (e.g., freezing 10 parameters)
    var constraintBasis = DenseMatrix.CreateIdentity(dims).SubMatrix(0, dims, 10, 90);
    var constraintBlade = parameterSpace.Subspace(constraintBasis, 1.0, assumeOrthonormal: false);

    // 6. Project the natural gradient onto the allowable parameter subspace
    // Ensures the update respects the metric while locking the frozen parameters.
    var constrainedUpdate = constraintBlade.ProjectVector(naturalGradient);

    Console.WriteLine($"naturalStepSize = {naturalStepSize}");
}
```
**Expected Outcome:** `naturalStepSize` is the length of the update in the Fisher metric, which measures the change of the distribution, unlike the Euclidean norm. `constrainedUpdate` has zeros in the frozen dimensions, and accounts for the correlations in the metric.

---

### **14. Kinematics: Plücker Coordinates and the Klein Quadric (6D, Non-Diagonal, Indefinite)**

**Domain:** Mechanics / Ray Optics (Medium Dimension).
**Concept:** Lines in 3D space can be represented as 6D vectors (Plücker coordinates). The space of all valid 3D lines forms a manifold called the Klein Quadric, governed by a symmetric metric with a $(3,3)$ signature. Two lines intersect if and only if their inner product under this metric is zero.

```csharp
public static void KleinQuadricExample()
{
    // 1. Define the Klein Metric (Signature: 3 Positive, 3 Negative)
    // It is an anti-diagonal block matrix mapping rotational to translational components.
    var kleinMetric = DenseMatrix.OfArray(new double[,]
    {
        { 0, 0, 0, 1, 0, 0 },
        { 0, 0, 0, 0, 1, 0 },
        { 0, 0, 0, 0, 0, 1 },
        { 1, 0, 0, 0, 0, 0 },
        { 0, 1, 0, 0, 0, 0 },
        { 0, 0, 1, 0, 0, 0 }
    });

    var lineSpace = SylvesterQuadraticSpace.Sylvester(kleinMetric);

    // 2. Define two lines in 3D space using Plücker coordinates [Direction, Moment]
    // Line A passes through origin along Z axis
    var lineA = DenseVector.OfArray(new double[] { 0, 0, 1, 0, 0, 0 });
    
    // Line B intersects Line A at (0,0,5) parallel to X axis
    var lineB = DenseVector.OfArray(new double[] { 1, 0, 0, 0, 5, 0 });

    // Line C passes through (5,0,0) parallel to the Y axis, so it is skew to Line A (does not intersect)
    var lineC = DenseVector.OfArray(new double[] { 0, 1, 0, 0, 0, 5 });

    // 3. Check for intersection using the indefinite inner product
    // A reciprocal product of 0 means the lines are coplanar/intersecting.
    double intersectionAB = lineSpace.InnerProduct(lineA, lineB); // Expected: 0
    double intersectionAC = lineSpace.InnerProduct(lineA, lineC); // Expected: Non-zero

    // 4. Create a Line Complex (a 3D linear subspace of lines)
    var complexBasis = DenseMatrix.OfArray(new double[,]
    {
        { 1, 0, 0 },
        { 0, 1, 0 },
        { 0, 0, 1 },
        { 0.5, 0, 0 },
        { 0, 0.5, 0 },
        { 0, 0, 0.5 }
    });
    
    var complexBlade = lineSpace.Subspace(complexBasis);

    // 5. Find the reciprocal line complex
    // Generates the dual basis in the indefinite space.
    var reciprocalComplex = complexBlade.GetReciprocalSubspace();

    Console.WriteLine($"intersectionAB = {intersectionAB}");
    Console.WriteLine($"intersectionAC = {intersectionAC}");
    Console.WriteLine($"SubspaceDimensions = {reciprocalComplex.SubspaceDimensions}");
}
```
**Expected Outcome:** `IsPositiveDefinite` is `false`. `intersectionAB` is 0, so the lines intersect. `intersectionAC` is 5, which is the distance of the lines multiplied by the sine of the angle between them. `GetReciprocalSubspace` returns the reciprocal blade of the 3D subspace.

---

### **15. Projective Geometry: Absolute Dual Conics (3D, Non-Diagonal, Degenerate)**

**Domain:** Computer Vision / Camera Calibration (Small Dimension).
**Concept:** In uncalibrated stereo vision, the Absolute Dual Conic (ADC) encapsulates the camera's internal parameters (focal length, principal point). It is represented by a 3x3 symmetric matrix. If the camera has zero skew, the matrix is non-diagonal but positive definite. If we look at a parabolic mirror reflection, the conic metric becomes degenerate (rank 2).

```csharp
public static void DualConicExample()
{
    // 1. Define a Degenerate Dual Conic Metric (Rank 2)
    // Represents a degenerate conic (e.g., two intersecting lines in the dual space)
    var conicMetric = DenseMatrix.OfArray(new double[,]
    {
        {  2.0, -1.0,  0.0 },
        { -1.0,  1.5,  0.0 },
        {  0.0,  0.0,  0.0 } // The Z-projective axis is singular
    });

    var conicSpace = SylvesterQuadraticSpace.Sylvester(conicMetric);

    // 2. Define two projective lines (represented as vectors in the dual space)
    var line1 = DenseVector.OfArray(new double[] { 1.0, 2.0, 5.0 });
    var line2 = DenseVector.OfArray(new double[] { 3.0, 1.0, -4.0 });

    // 3. Measure angular separation relative to the degenerate conic
    // Calculates the cosine of the angle between two lines under the metric.
    double dot = conicSpace.InnerProduct(line1, line2);
    double norm1 = Math.Sqrt(conicSpace.InnerProduct(line1, line1));
    double norm2 = Math.Sqrt(conicSpace.InnerProduct(line2, line2));
    
    double conicAngle = Math.Acos(dot / (norm1 * norm2));

    // 4. Extract the underlying similarity transform
    // A symmetric positive semidefinite M has the root U*sqrt(S), with (U*sqrt(S))*(U*sqrt(S))^T = M.
    var svd = conicSpace.GetMetricMatrix().Svd();
    var conicRootTransform = svd.U * DenseMatrix.Build.Diagonal(svd.S.Select(Math.Sqrt).ToArray());
                             
    // 5. Project a point onto the non-degenerate subspace
    var planeBasis = DenseMatrix.OfArray(new double[,] { { 1, 0 }, { 0, 1 }, { 0, 0 } });
    var validBlade = conicSpace.Subspace(planeBasis);
    var safeProjection = validBlade.ProjectVector(line1);

    Console.WriteLine($"conicAngle = {conicAngle}");
    Console.WriteLine($"safeProjection = {safeProjection}");
}
```
**Expected Outcome:** `IsDegenerate` is `true`. `InnerProduct` ignores the z components. The angle is well defined because both vectors have a component outside the null direction. `safeProjection` is the x and y part of `line1`.

---

### **16. Quantum Information: Bures Metric / Density Subspaces (15D, Non-Diagonal, Positive Definite)**

**Domain:** Quantum Computing (Medium Dimension).
**Concept:** The space of 2-qubit mixed states can be represented using a 15-dimensional basis of SU(4) generators (generalized Pauli matrices). The Bures metric measures the statistical distance (fidelity) between these quantum states. It is a highly non-diagonal, positive definite Riemannian metric.

```csharp
public static void QuantumFidelityExample()
{
    int dims = 15;

    // 1. Generate a Bures Metric Tensor for a specific local density matrix
    // In reality, this requires solving the Lyapunov equation, but we simulate a valid SPD tensor here.
    var randomStateData = DenseMatrix.CreateRandom(dims, dims, new Normal(0.0, 1.0, new Random(777)));
    var buresMetric = randomStateData.TransposeThisAndMultiply(randomStateData) + 
                      DenseMatrix.CreateIdentity(dims) * 0.05;

    var buresSpace = SylvesterQuadraticSpace.Sylvester(buresMetric);

    // 2. Define an Error-Correction Subspace (e.g., a 5D code space)
    var codeBasis = DenseMatrix.CreateRandom(dims, 5, new Normal(0.0, 1.0, new Random(888)));
    var codeBlade = buresSpace.Subspace(codeBasis, 1.0, assumeOrthonormal: false);

    // 3. Define an incoming noisy quantum state (15D vector of Pauli expectations)
    var noisyState = DenseVector.CreateRandom(dims, new Normal(0.0, 1.0, new Random(999)));

    // 4. Quantum Error Correction via Subspace Projection
    // We project the noisy state back into the valid code space. Using the Bures metric 
    // ensures we find the statistically closest valid quantum state, maximizing fidelity.
    var correctedState = codeBlade.ProjectVector(noisyState);

    // 5. Calculate the Information Loss (Syndrome)
    var errorSyndrome = codeBlade.RejectVector(noisyState);

    // 6. Compare two different quantum code variants using Principal Angles
    var alternativeCodeBasis = DenseMatrix.CreateRandom(dims, 5, new Normal(0.0, 1.0, new Random(111)));
    var altCodeBlade = buresSpace.Subspace(alternativeCodeBasis, 1.0, assumeOrthonormal: false);
    
    // The smallest principal angle represents the maximum achievable fidelity 
    // overlapping between the two quantum error correction codes.
    var fidelityAngles = codeBlade.GetPrincipalAngles(altCodeBlade).ToList();

    Console.WriteLine($"Count = {fidelityAngles.Count}");
    Console.WriteLine($"L2Norm = {errorSyndrome.L2Norm()}");
}
```
**Expected Outcome:** `correctedState` is the state of the code space that is nearest to the noisy state in the metric. `fidelityAngles` has 5 principal angles.

### **17. Structural Engineering: FEA Stiffness Matrix and Rigid Body Modes (200D, Semi-Definite, Degenerate)**

**Domain:** Finite Element Analysis (Large Dimension).
**Concept:** In structural mechanics, the global stiffness matrix $K$ is symmetric and relates nodal displacements to forces. The strain energy is exactly $E = \frac{1}{2} x^T K x$. Crucially, if the structure is unconstrained, $K$ is positive semi-definite (degenerate) because rigid body motions (translations/rotations) cause zero strain energy. These rigid body modes are the null space (the radical) of the metric.

```csharp
public static void FiniteElementAnalysisExample()
{
    int dofs = 200;

    // 1. Synthesize a Global Stiffness Matrix (Symmetric, Semi-Definite)
    var localStiffness = DenseMatrix.CreateRandom(dofs, dofs, new Normal(0.0, 1.0, new Random(101)));
    var stiffnessMatrix = localStiffness.TransposeThisAndMultiply(localStiffness);

    // Artificially induce a 6D null-space (representing 6 unconstrained rigid body modes)
    // We do this by projecting the stiffness matrix to remove rank.
    var svd = stiffnessMatrix.Svd(true);
    var constrainedS = svd.S.Clone();
    for (int i = dofs - 6; i < dofs; i++) constrainedS[i] = 0.0; // Zero out smallest 6 singular values
    
    stiffnessMatrix = svd.U * DenseMatrix.Build.Diagonal(constrainedS.ToArray()) * svd.VT;

    var deformationSpace = SylvesterQuadraticSpace.Sylvester(stiffnessMatrix);

    // 2. Define a nodal displacement vector
    var displacement = DenseVector.CreateRandom(dofs, new Normal(0.0, 1.0, new Random(202)));

    // 3. Compute the Strain Energy 
    // E = 0.5 * x^T * K * x
    // DistanceSquared to the origin evaluates the quadratic form.
    double strainEnergy = 0.5 * deformationSpace.DistanceSquared(displacement, DenseVector.Create(dofs, 0.0));

    // 4. Extract the Rigid Body Modes (The Null Space of the Metric)
    // A vector has 0 strain energy if it lies in the null space of K.
    // The space finds the rank of the metric; the kernel of K gives a basis of the null space.
    var kernel = deformationSpace.GetMetricMatrix().Svd().VT.SubMatrix(dofs - 6, 6, 0, dofs).Transpose();
    var rigidBodyModes = EuclideanQuadraticSpace.Euclidean(dofs).Subspace(kernel);

    // 5. Remove rigid body motion from the displacement vector
    // Every inner product with a rigid body mode is zero in the metric K, so the modes are removed with the
    // Euclidean rejection. This does not change the strain energy.
    var trueDeformation = rigidBodyModes.RejectVector(displacement);
    double energyAfterwards = 0.5 * deformationSpace.NormSquared(trueDeformation);

    Console.WriteLine($"strainEnergy = {strainEnergy}");
    Console.WriteLine($"energyAfterwards = {energyAfterwards}");
    Console.WriteLine($"IsDegenerate = {deformationSpace.IsDegenerate}");
}
```
**Expected Outcome:** `IsDegenerate` is `true`. `trueDeformation` is the part of the displacement without rigid body motion, and it has the same strain energy as the full displacement.

---

### **18. Optimal Control: LQR Cost Space with Cross-Penalties (14D, Non-Diagonal, Positive Definite)**

**Domain:** Control Theory / Robotics (Medium Dimension).
**Concept:** In a Linear Quadratic Regulator (LQR), the cost function is $J = \int (x^T Q x + u^T R u + 2 x^T N u) dt$. This defines a joint 14D metric space (10 states, 4 controls) where the cross-term matrix $N$ couples the states and actions into a non-diagonal, symmetric positive-definite metric.

```csharp
public static void OptimalControlLQRExample()
{
    int stateDims = 10;
    int controlDims = 4;
    int totalDims = stateDims + controlDims;

    // 1. Construct the LQR Joint Cost Metric
    var costMetric = DenseMatrix.Create(totalDims, totalDims, 0.0);
    
    // Q (State Penalty): 10x10 Positive Definite
    var qMatrix = DenseMatrix.CreateIdentity(stateDims) * 10.0;
    costMetric.SetSubMatrix(0, 0, qMatrix);

    // R (Control Penalty): 4x4 Positive Definite
    var rMatrix = DenseMatrix.CreateIdentity(controlDims) * 1.0;
    costMetric.SetSubMatrix(stateDims, stateDims, rMatrix);

    // N (Cross-Penalty between state and control): 10x4 and 4x10
    var nMatrix = DenseMatrix.CreateRandom(stateDims, controlDims, new Normal(0.0, 1.0, new Random(303))) * 0.5;
    costMetric.SetSubMatrix(0, stateDims, nMatrix);
    costMetric.SetSubMatrix(stateDims, 0, nMatrix.Transpose());

    var lqrSpace = SylvesterQuadraticSpace.Sylvester(costMetric);

    // 2. Define a combined state-action vector [x; u]
    var stateAction = DenseVector.CreateRandom(totalDims, new Normal(0.0, 1.0, new Random(404)));

    // 3. Compute Instantaneous Cost
    // Cost = z^T * M * z
    double instantaneousCost = lqrSpace.DistanceSquared(stateAction, DenseVector.Create(totalDims, 0.0));

    // 4. Enforce a linear safety envelope (e.g., altitude + throttle < threshold)
    // We define a hyperplane via a normal vector. 
    var safetyNormal = DenseVector.Create(totalDims, 0.0);
    safetyNormal[2] = 1.0; // Assume index 2 is altitude
    safetyNormal[10] = 1.0; // Assume index 10 is throttle

    // 5. Project the state-action vector onto the safety hyperplane
    // Because the metric is coupled, minimizing the distance to the hyperplane under this metric 
    // automatically balances the trade-off between altering the state vs altering the control input
    // according to their respective cost weights (Q, R, N).
    var safeStateAction = lqrSpace.HyperplaneFromEuclideanNormal(safetyNormal).ProjectVector(stateAction);

    Console.WriteLine($"instantaneousCost = {instantaneousCost}");
    Console.WriteLine($"normal * safeStateAction = {safetyNormal * safeStateAction}");
}
```
**Expected Outcome:** `safeStateAction` is the vector of the hyperplane that is nearest to the state-action vector in the cost metric, so both the state and the control inputs change. Its product with the normal is zero to rounding error.

---

### **19. Kinematics: Dual Quaternion Motor Space (8D, Indefinite)**

**Domain:** 3D Animation / Rigid Body Kinematics (Small Dimension).
**Concept:** Dual quaternions ($q = r + \epsilon d$) represent 3D rotations and translations. In the 8D space of their coordinates, the Study quadric is given by a metric that couples the real and the dual part. The real part alone and the dual part alone are totally null subspaces, but the metric is regular, with the signature $(4, 4)$.

```csharp
public static void DualQuaternionMotorExample()
{
    // 1. Define the 8D Motor Metric (Real part + Dual part)
    // The inner product for the Study quadric couples the real and dual parts, 
    // but the dual-dual block is strictly zero.
    var motorMetric = DenseMatrix.Create(8, 8, 0.0);
    
    // Real-Dual and Dual-Real coupling (Indefinite cross-terms)
    for (int i = 0; i < 4; i++)
    {
        motorMetric[i, i + 4] = 0.5;
        motorMetric[i + 4, i] = 0.5;
    }

    var motorSpace = SylvesterQuadraticSpace.Sylvester(motorMetric);

    // 2. Define two spatial displacements (Motors / Dual Quaternions)
    // Motor A: Pure rotation around X axis
    var motorA = DenseVector.OfArray(new double[] { 0.707, 0.707, 0.0, 0.0,  0.0, 0.0, 0.0, 0.0 });
    
    // Motor B: Rotation around Y axis + Translation along Z
    var motorB = DenseVector.OfArray(new double[] { 0.707, 0.0, 0.707, 0.0,  0.0, 0.0, 0.0, 2.5 });

    // 3. Check Commutativity / Intersection via the Motor Metric
    // In dual quaternion algebra, the metric inner product relates to the 
    // intersecting perpendicular distance between the screw axes.
    double screwDistance = motorSpace.InnerProduct(motorA, motorB);

    // 4. Map a joint constraint using a 3D Subspace Blade
    // Each basis vector couples a real component with a dual one. A subspace of real components only is totally null
    // and has no reciprocal.
    var hingeBasis = DenseMatrix.OfArray(new double[,]
    {
        { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 0, 0, 0 }, // Real quaternion part
        { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 0 } // Dual part
    });

    var hingeBlade = motorSpace.Subspace(hingeBasis);

    // 5. Extract the Reciprocal Motor Frame
    // Generates the dynamically dual wrench basis (forces/torques) corresponding to the kinematic twists.
    var reciprocalWrenches = hingeBlade.GetReciprocalSubspace();

    Console.WriteLine($"screwDistance = {screwDistance}");
    Console.WriteLine($"MetricGramRank = {hingeBlade.MetricGramRank}");
}
```
**Expected Outcome:** `IsPositiveDefinite` and `IsDegenerate` are both `false`. The subspace has a Gram matrix of rank 3, so `GetReciprocalSubspace` returns its reciprocal blade. For a totally null subspace, the method throws an `InvalidOperationException`.

---

### **20. Information Geometry: Statistical Manifold Contractions (3D, Positive Definite, Non-Diagonal)**

**Domain:** Statistics / Information Geometry (Small Dimension).
**Concept:** On a statistical manifold (like the space of Normal distributions parameterized by $\mu_1, \mu_2, \sigma$), the Fisher Information Matrix acts as a localized Riemannian metric. Operations on blades in this space represent conditional statistical constraints.

```csharp
public static void StatisticalManifoldExample()
{
    // 1. Define Local Fisher Information Metric for a bivariate Gaussian
    // Non-diagonal because the means might be correlated with the variance in this specific parameterization.
    var fisherMetric = DenseMatrix.OfArray(new double[,]
    {
        {  2.5, -0.2,  0.1 }, // d_mu1
        { -0.2,  1.8, -0.3 }, // d_mu2
        {  0.1, -0.3,  3.0 }  // d_sigma
    });

    var infoSpace = SylvesterQuadraticSpace.Sylvester(fisherMetric);

    // 2. Define two statistical constraints (Blades)
    // Constraint A: Variations only in the means (2D Blade)
    var meanSubspaceBasis = DenseMatrix.OfArray(new double[,]
    {
        { 1.0, 0.0 }, 
        { 0.0, 1.0 }, 
        { 0.0, 0.0 }
    });
    var meanBlade = infoSpace.Subspace(meanSubspaceBasis);

    // Constraint B: Simultaneous variation of mu_1 and sigma (1D Blade / Vector)
    var coupledSubspaceBasis = DenseMatrix.OfArray(new double[,]
    {
        { 1.0 }, 
        { 0.0 }, 
        { 0.5 }
    });
    var coupledBlade = infoSpace.Subspace(coupledSubspaceBasis);

    // 3. Compute the Fat Dot (Symmetric Inner Product)
    // The Fat Dot (Dorst/Fontijne) contracts the smaller blade out of the larger one.
    // Geometrically, it finds the part of the 'mean constraint' that overlaps with the 'coupled constraint'
    // under the Fisher Information metric.
    var metricContraction = meanBlade.SymmetricInnerProduct(coupledBlade);

    // 4. Apply a Similarity Map (Natural Gradient Flow Update)
    // Simulates an isomorphic push-forward of the statistical constraint manifold.
    var randomGenerator = DenseMatrix.OfArray(new double[,]
    {
        { 0.0,  0.1, -0.1 },
        { -0.1, 0.0,  0.2 },
        { 0.1, -0.2,  0.0 }
    });

    // An isometry generator B satisfies B^T M + M B = 0, so take the metric-skew part of the matrix
    var m = infoSpace.GetMetricMatrix();
    var gradientFlowGenerator = 0.5 * (randomGenerator - infoSpace.GetMetricMatrixInverse() * randomGenerator.Transpose() * m);
    var flowMap = infoSpace.SimilitudeFromBivectorIsometryGeneratorMatrix(gradientFlowGenerator);
    
    // Map the mean constraint through the flow
    var updatedMeanBlade = flowMap.MapSubspace(meanBlade);

    Console.WriteLine($"SubspaceDimensions = {metricContraction.SubspaceDimensions}");
    Console.WriteLine($"SubspaceDimensions = {updatedMeanBlade.SubspaceDimensions}");
}
```
**Expected Outcome:** `coupledBlade` has a lower grade (1) than `meanBlade` (2), so `SymmetricInnerProduct` is the contraction of the one out of the other, and the result has the grade 1. `flowMap` is an isometry of the Fisher metric, so `updatedMeanBlade` has the same dimension and the same magnitude as `meanBlade`.

