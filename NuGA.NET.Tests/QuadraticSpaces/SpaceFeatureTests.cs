using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using MathNet.Numerics.LinearAlgebra.Factorization;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.SymmetryOperators;
using NuGA.NET.SymmetryOperators.TimeFrequency;
using Xunit;

namespace NuGA.NET.Tests.QuadraticSpaceClasses;

/// <summary>
/// Checks the features that came from the Python port: metric signatures and uniform factories, coordinate maps, frame
/// isometries of degenerate metrics, commuting blades in large dimensions, and the reports of inaccurate results.
/// </summary>
public class SpaceFeatureTests
{
    private static double NextGaussian(Random random)
        => Math.Sqrt(-2 * Math.Log(1 - random.NextDouble())) * Math.Cos(2 * Math.PI * random.NextDouble());

    private static Matrix<double> RandomMatrix(Random random, int rows, int columns)
        => DenseMatrix.Create(rows, columns, (_, _) => NextGaussian(random));

    private static Matrix<double> RandomSkew(Random random, int n)
    {
        var a = RandomMatrix(random, n, n);

        return a - a.Transpose();
    }

    private static void AssertNear(Matrix<double> expected, Matrix<double> actual, double tolerance)
        => Assert.True(
            (expected - actual).FrobeniusNorm() <= tolerance * Math.Max(1, expected.FrobeniusNorm()),
            $"error {(expected - actual).FrobeniusNorm():E2}"
        );

    /// <summary>Collects the warnings raised by this thread while the action runs.</summary>
    private static List<string> WarningsOf(Action action)
    {
        var thread = Environment.CurrentManagedThreadId;
        var messages = new List<string>();
        void Handler(string message)
        {
            if (Environment.CurrentManagedThreadId == thread) messages.Add(message);
        }

        NumericalAccuracy.WarningRaised += Handler;
        try { action(); }
        finally { NumericalAccuracy.WarningRaised -= Handler; }

        return messages;
    }


    [Fact]
    public void FamiliesAgreeOnTheSignature()
    {
        const int n = 5;
        QuadraticSpaceBase[][] spaces =
        [
            [EuclideanQuadraticSpace.Euclidean(n), CanonicalQuadraticSpace.Euclidean(n), SylvesterQuadraticSpace.Euclidean(n), WittQuadraticSpace.Euclidean(n)],
            [CanonicalQuadraticSpace.AntiEuclidean(n), SylvesterQuadraticSpace.AntiEuclidean(n), WittQuadraticSpace.AntiEuclidean(n)],
            [CanonicalQuadraticSpace.Minkowski(n), SylvesterQuadraticSpace.Minkowski(n), WittQuadraticSpace.Minkowski(n)],
            [CanonicalQuadraticSpace.Lorentzian(n), SylvesterQuadraticSpace.Lorentzian(n), WittQuadraticSpace.Lorentzian(n)],
            [CanonicalQuadraticSpace.SemiEuclidean(3, 2), SylvesterQuadraticSpace.SemiEuclidean(3, 2), WittQuadraticSpace.SemiEuclidean(3, 2), WittQuadraticSpace.FromSignature(3, 2)],
            [CanonicalQuadraticSpace.FromSignature(2, 1, 2), SylvesterQuadraticSpace.FromSignature(2, 1, 2)],
            [CanonicalQuadraticSpace.Galilean(n), SylvesterQuadraticSpace.Galilean(n)]
        ];
        (int, int, int)[] expected = [(5, 0, 0), (0, 5, 0), (4, 1, 0), (1, 4, 0), (3, 2, 0), (2, 1, 2), (4, 0, 1)];

        for (var i = 0; i < spaces.Length; i++)
            foreach (var space in spaces[i])
            {
                Assert.Equal(expected[i], space.Signature);
                Assert.Equal(i == 2, space.HasMinkowskiSignature);
                Assert.Equal(i == 6, space.HasGalileanSignature);
            }

        Assert.Throws<ArgumentOutOfRangeException>(() => WittQuadraticSpace.FromSignature(2, 1, 1));
    }

    [Fact]
    public void SignatureOfADenseMetric()
    {
        var q = RandomMatrix(new Random(1), 4, 4).QR().Q;
        var space = SylvesterQuadraticSpace.Sylvester(q * DiagonalMatrix.OfDiagonal(4, 4, [3d, 0.5, -2, 7]) * q.Transpose());

        Assert.Equal((3, 1, 0), space.Signature);
        Assert.True(space.HasMinkowskiSignature);
    }

    [Fact]
    public void CanonicalSpacesRejectOtherDiagonalValues()
    {
        Assert.Throws<ArgumentException>(() => CanonicalQuadraticSpace.Canonical([1d, 2, -1]));
        Assert.Throws<ArgumentException>(() => CanonicalQuadraticSpace.Canonical([1d, double.NaN]));
    }

    [Fact]
    public void BaseSpaceMapsKeepTheInnerProduct()
    {
        var random = new Random(2);
        var witt = WittQuadraticSpace.Witt(4, 2);
        var u = RandomMatrix(random, 6, 1).Column(0);
        var v = RandomMatrix(random, 6, 1).Column(0);

        Assert.Equal(witt.InnerProduct(u, v), witt.BaseMetricSpace.InnerProduct(witt.MapVectorToBaseSpace(u), witt.MapVectorToBaseSpace(v)), 13);
        Assert.True((witt.MapVectorFromBaseSpace(witt.MapVectorToBaseSpace(u)) - u).L2Norm() < 1e-15);

        var sylvester = witt.ToSylvesterSpace();
        Assert.Same(sylvester.BaseMetricSpace, sylvester.CanonicalSpace);
        Assert.Same(sylvester.BaseMetricSpace, sylvester.ToCanonicalSpace());
    }

    [Fact]
    public void SimilitudeOfABivectorWithAScale()
    {
        var space = CanonicalQuadraticSpace.Minkowski(5);
        var bivector = space.BivectorFromCoefficientsMatrix(RandomSkew(new Random(3), 5) * 0.2);
        var similitude = space.SimilitudeFromBivector(bivector, 2.5);

        Assert.Equal(2.5, similitude.ScalingFactor);
        AssertNear(bivector.ExpAsMatrix() * 2.5, similitude.GetSimilarityMatrix(), 1e-12);
        Assert.Throws<ArgumentException>(() => CanonicalQuadraticSpace.Euclidean(5).SimilitudeFromBivector(bivector));
        Assert.Throws<ArgumentException>(() => space.SimilitudeFromBivector(bivector, double.NaN));
    }

    [Fact]
    public void ExponentialReportsOverflow()
    {
        var space = CanonicalQuadraticSpace.Minkowski(4);
        var c = new DenseMatrix(4, 4) { [0, 3] = 800, [3, 0] = -800 };

        Assert.Throws<OverflowException>(() => space.BivectorFromCoefficientsMatrix(c).ExpAsMatrix());
    }


    [Theory]
    [InlineData(3, 1, 1)]
    [InlineData(5, 1, 3)]
    [InlineData(6, 2, 6)]
    [InlineData(8, 3, 4)]
    [InlineData(24, 2, 10)]
    public void FrameIsometryOfADegenerateMetric(int n, int r, int k)
    {
        var random = new Random(n);
        var rotation = RandomMatrix(random, n, n).QR().Q;
        var canonical = CanonicalQuadraticSpace.FromSignature(n - r - 1, 1, r);
        var dense = SylvesterQuadraticSpace.Sylvester(canonical, rotation);

        // An exact isometry: an isometry of the non-degenerate block, and a shear into the radical.
        var m = n - r;
        var block = CanonicalQuadraticSpace.Minkowski(m).BivectorFromCoefficientsMatrix(RandomSkew(random, m) * (0.5 / m)).ExpAsMatrix();
        var isometry = DenseMatrix.CreateIdentity(n);
        isometry.SetSubMatrix(0, 0, block);
        isometry.SetSubMatrix(m, 0, RandomMatrix(random, r, m));
        Assert.True(canonical.IsMetricIsometry(isometry));

        var a = RandomMatrix(random, n, k);
        AssertNear(isometry * a, canonical.GetOptimalFrameIsometryMatrix(a, isometry * a) * a, 1e-11);
        Assert.True(canonical.IsMetricIsometry(canonical.GetOptimalFrameIsometryMatrix(a, isometry * a)));
        Assert.True(canonical.IsMetricIsometry(canonical.GetOptimalFrameRotationMatrix(a, isometry * a)));

        var toDense = dense.MapColumnVectorsFromBaseSpace(DenseMatrix.CreateIdentity(n));
        var source = toDense * a;
        var target = toDense * isometry * a;
        var found = dense.GetOptimalFrameIsometryMatrix(source, target);
        Assert.True(dense.IsMetricIsometry(found));
        AssertNear(target, found * source, 1e-11);
    }

    [Fact]
    public void FrameIsometryOfAStrongBoost()
    {
        // The Newton steps for this badly conditioned isometry stall above the fixed convergence tolerance.
        var space = CanonicalQuadraticSpace.Minkowski(4);
        var c = new DenseMatrix(4, 4) { [0, 3] = 7, [3, 0] = -7, [1, 2] = 0.4, [2, 1] = -0.4 };
        var boost = space.BivectorFromCoefficientsMatrix(c).ExpAsMatrix();
        var a = RandomMatrix(new Random(5), 4, 4);

        var warnings = WarningsOf(() =>
        {
            var found = space.GetOptimalFrameIsometryMatrix(a, boost * a);
            Assert.True(space.IsMetricIsometry(found));
            AssertNear(boost, found, 1e-8);
        });
        Assert.Empty(warnings);
    }


    [Theory]
    [InlineData(4)]
    [InlineData(5)]
    [InlineData(8)]
    [InlineData(17)]
    [InlineData(32)]
    [InlineData(64)]
    public void LorentzianBivectorsSplitIntoCommutingBlades(int n)
    {
        var space = CanonicalQuadraticSpace.Minkowski(n);
        var c = RandomSkew(new Random(n), n);
        var bivector = space.BivectorFromCoefficientsMatrix(c);

        var warnings = WarningsOf(() =>
        {
            var blades = bivector.DecomposeToBlades().ToList();
            Assert.True(blades.Count <= n / 2);

            var sum = blades.Aggregate((Matrix<double>)new DenseMatrix(n, n), (s, b) => s + b.GetBivectorMatrix());
            AssertNear(c, sum, 1e-9);

            var eta = DiagonalMatrix.OfDiagonal(n, n, space.GetMetricMatrixDiagonal());
            var generators = blades.Select(b => b.GetBivectorMatrix() * eta).ToList();
            var scale = c.FrobeniusNorm() * c.FrobeniusNorm();
            for (var i = 0; i < generators.Count; i++)
                for (var j = 0; j < i; j++)
                    Assert.True((generators[i] * generators[j] - generators[j] * generators[i]).FrobeniusNorm() < 1e-8 * scale);
        });
        Assert.Empty(warnings);
    }

    [Fact]
    public void RepeatedAnglesAndNullPlanesSplit()
    {
        // Two rotations by the same angle, a boost, and separately a null rotation, moved by an isometry.
        var random = new Random(4);
        var space = CanonicalQuadraticSpace.Minkowski(7);
        var frame = space.BivectorFromCoefficientsMatrix(RandomSkew(random, 7) * 0.2).ExpAsMatrix();
        var c1 = new DenseMatrix(7, 7) { [0, 1] = 1, [2, 3] = 1, [4, 6] = 0.5 };
        var c2 = new DenseMatrix(7, 7) { [0, 1] = 1, [2, 3] = 0.5, [4, 5] = 1, [4, 6] = 1 };

        foreach (var c in new[] { c1, c2 })
        {
            var skew = frame * (c - c.Transpose()) * frame.Transpose();
            Assert.Empty(WarningsOf(() =>
            {
                var blades = space.BivectorFromCoefficientsMatrix((skew - skew.Transpose()) * 0.5).DecomposeToBlades().ToList();
                Assert.Equal(3, blades.Count);
                AssertNear(skew, blades.Aggregate((Matrix<double>)new DenseMatrix(7, 7), (s, b) => s + b.GetBivectorMatrix()), 1e-9);
            }));
        }
    }

    [Fact]
    public void NullPlanesInADegenerateMetricSplit()
    {
        // Each plane contains a radical direction, so L² = 0 exactly.
        var space = CanonicalQuadraticSpace.FromSignature(3, 0, 2);
        var c = new DenseMatrix(5, 5) { [0, 3] = 1, [3, 0] = -1, [1, 4] = 2, [4, 1] = -2 };

        Assert.Empty(WarningsOf(() =>
        {
            var blades = space.BivectorFromCoefficientsMatrix(c).DecomposeToBlades().ToList();
            Assert.Equal(2, blades.Count);
            AssertNear(c, blades.Aggregate((Matrix<double>)new DenseMatrix(5, 5), (s, b) => s + b.GetBivectorMatrix()), 1e-12);
        }));
    }

    [Fact]
    public void SplitSignatureWithoutCommutingBladesIsReported()
    {
        // L has a quadruple of complex eigenvalues ±a ± ib, so no commuting real blades exist.
        var space = CanonicalQuadraticSpace.SemiEuclidean(2, 2);
        var c = new DenseMatrix(4, 4) { [0, 1] = 1, [2, 3] = -1, [0, 2] = 0.7, [1, 3] = 0.7 };
        var skew = c - c.Transpose();
        var eigenvalues = (skew * DiagonalMatrix.OfDiagonal(4, 4, [1d, 1, -1, -1])).Evd().EigenValues;
        Assert.All(eigenvalues, x => Assert.True(Math.Abs(x.Real) > 0.1 && Math.Abs(x.Imaginary) > 0.1));

        var warnings = WarningsOf(() =>
        {
            var blades = space.BivectorFromCoefficientsMatrix(skew).DecomposeToBlades().ToList();
            AssertNear(skew, blades.Aggregate((Matrix<double>)new DenseMatrix(4, 4), (s, b) => s + b.GetBivectorMatrix()), 1e-10);
        });
        Assert.Single(warnings);
    }


    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    public void OpnsAttitudesDoNotDependOnTheDecoder(int k)
    {
        var random = new Random(k);
        const int n = 4;
        var canonical = CanonicalCGaGeometricSpace.Create(n);
        var witt = WittCGaGeometricSpace.Create(n);
        var attitude = EuclideanQuadraticSpace.Euclidean(n).Subspace(RandomMatrix(random, n, k).QR(QRMethod.Thin).Q);
        var center = RandomMatrix(random, n, 1).Column(0);

        void Check(Matrix<double> b1, double w1, Matrix<double> b2, double w2)
        {
            Assert.Equal(w1, w2, 12);
            AssertNear(b1, b2, 1e-12);
        }

        {
            var (round, tangent, flat, direction) = (canonical.OpnsRound(center, attitude, 0.7), canonical.OpnsTangent(center, attitude), canonical.OpnsFlat(center, attitude), canonical.OpnsDirection(attitude));
            foreach (var (blade, expected) in new[]
                     {
                         (round, canonical.DecodeOpnsRoundCGaAttitude(round)), (tangent, canonical.DecodeOpnsTangentCGaAttitude(tangent)),
                         (flat, canonical.DecodeOpnsFlatCGaAttitude(flat)), (direction, canonical.DecodeOpnsDirectionCGaAttitude(direction))
                     })
            {
                var actual = canonical.DecodeOpnsBladeCGaAttitude(blade);
                Check(expected.GetBasisMatrix(), expected.Weight, actual.GetBasisMatrix(), actual.Weight);
            }
        }
        {
            var (round, tangent, flat, direction) = (witt.OpnsRound(center, attitude, 0.7), witt.OpnsTangent(center, attitude), witt.OpnsFlat(center, attitude), witt.OpnsDirection(attitude));
            foreach (var (blade, expected) in new[]
                     {
                         (round, witt.DecodeOpnsRoundCGaAttitude(round)), (tangent, witt.DecodeOpnsTangentCGaAttitude(tangent)),
                         (flat, witt.DecodeOpnsFlatCGaAttitude(flat)), (direction, witt.DecodeOpnsDirectionCGaAttitude(direction))
                     })
            {
                var actual = witt.DecodeOpnsBladeCGaAttitude(blade);
                Check(expected.GetBasisMatrix(), expected.Weight, actual.GetBasisMatrix(), actual.Weight);
            }
        }
    }


    [Theory]
    [InlineData(1e-3)]
    [InlineData(1e-7)]
    [InlineData(1e-11)]
    public void MinorAxisOfANearlyLinearPolarization(double minor)
    {
        // The ellipse with the semi-axes 1 and `minor`, at a general phase.
        var q = RandomMatrix(new Random(6), 5, 2).QR(QRMethod.Thin).Q;
        var phase = Complex.FromPolarCoordinates(1, 0.8);
        var w = MathNet.Numerics.LinearAlgebra.Complex.DenseVector.Create(5, i => phase * new Complex(q[i, 0], minor * q[i, 1]));

        var (a, b) = InstantaneousPolarization.SemiAxes(w);
        Assert.Equal(1d, a, 14);
        Assert.Equal(1d, b / minor, 4);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(5)]
    [InlineData(16)]
    [InlineData(64)]
    [InlineData(128)]
    public void CorePipelineInLargeDimensions(int n)
    {
        var random = new Random(n);
        foreach (var space in new[] { CanonicalQuadraticSpace.Euclidean(n), CanonicalQuadraticSpace.Minkowski(n), CanonicalQuadraticSpace.SemiEuclidean((n + 1) / 2, n / 2) })
        {
            var eta = DiagonalMatrix.OfDiagonal(n, n, space.GetMetricMatrixDiagonal());
            var k = (n + 1) / 2;
            var basis = RandomMatrix(random, n, k);
            var x = RandomMatrix(random, n, 1).Column(0);

            // Projection: the residual is metric-orthogonal to the subspace.
            var subspace = space.Subspace(basis);
            var residual = x - subspace.ProjectVector(x);
            Assert.True((basis.Transpose() * eta * residual).L2Norm() < 1e-9 * basis.FrobeniusNorm() * x.L2Norm());

            // The complement has the remaining dimension and is metric-orthogonal.
            var complement = subspace.Complement();
            Assert.Equal(n - k, complement.SubspaceDimensions);
            if (n > k)
                Assert.True((basis.Transpose() * eta * complement.GetBasisMatrix()).FrobeniusNorm() < 1e-10 * basis.FrobeniusNorm());

            // exp gives an isometry that matches the matrix exponential and its reflections, and log returns the generator.
            var c = RandomSkew(random, n) * (0.5 / n);
            var bivector = space.BivectorFromCoefficientsMatrix(c);
            var rotor = bivector.ExpAsMatrix();
            AssertNear(eta, rotor.Transpose() * eta * rotor, 1e-11);
            var similitude = bivector.Exp();
            AssertNear(rotor, similitude.GetSimilarityMatrix(), 1e-10);
            AssertNear(c, similitude.GetLogarithmBivector().CoefficientsMatrix, 1e-9);
        }
    }

    /// <summary>
    /// A conformal point is o + x + ½|x|² ∞ in the display basis, as in the CGA spaces.
    /// </summary>
    [Fact]
    public void ConformalDisplayBasisAgreesWithTheConformalSpace()
    {
        var specs = QuadraticSpaceBasisSpecs.CreateCGa(5);
        var point = CanonicalCGaGeometricSpace.Create(3).Point([1.0, 2.0, 3.0]);
        var coordinates = specs.BasisMap * point.BasisVector(0) * point.Weight;

        Assert.True((coordinates - DenseVector.OfArray([1, 1, 2, 3, 7])).L2Norm() < 1e-13);
        Assert.True((specs.BasisMap * specs.BasisMapInverse - DiagonalMatrix.CreateIdentity(5)).FrobeniusNorm() < 1e-15);
    }

    /// <summary>
    /// The motor of a dual quaternion moves points in the same way as the dual quaternion itself.
    /// </summary>
    [Fact]
    public void MotorsAgreeWithTheirDualQuaternion()
    {
        var motion = LinFloat64DualQuaternion.TranslationRotation(
            LinFloat64Vector3D.Create(1, -2, 0.5), LinFloat64Vector3D.Create(1, 2, 2) / 3, LinFloat64PolarAngle.FromRadians(0.7));
        var (r, t) = motion.GetRotationTranslation();
        var x = new[] { 0.3, -1.1, 2.0 };
        var expected = DenseVector.Create(3, i => r[i, 0] * x[0] + r[i, 1] * x[1] + r[i, 2] * x[2]) + DenseVector.OfArray([t.X, t.Y, t.Z]);

        var canonical = CanonicalCGaGeometricSpace.Create(3);
        var witt = WittCGaGeometricSpace.Create(3);
        var pga = PGaGeometricSpace.Create(3);
        foreach (var motor in new[] { canonical.MotorFromDualQuaternion3D(motion), canonical.PGaMotorFromDualQuaternion3D(motion) })
            Assert.True((canonical.DecodeIpnsHyperSphereCenter(motor.MapSubspace(canonical.Point(x))) - expected).L2Norm() < 1e-13);
        foreach (var motor in new[] { witt.MotorFromDualQuaternion3D(motion), witt.PGaMotorFromDualQuaternion3D(motion) })
            Assert.True((witt.DecodeIpnsHyperSphereCenter(motor.MapSubspace(witt.Point(x))) - expected).L2Norm() < 1e-13);

        // A plane n·x + δ = 0 moves to the plane with the normal R·n and the offset δ − (R·n)·t.
        var matrix = pga.MotorFromDualQuaternion3D(motion).GetSimilarityMatrix();
        for (var j = 0; j < 3; j++)
        {
            for (var i = 0; i < 3; i++)
                Assert.Equal(r[i, j], matrix[i, j], 13);
            Assert.Equal(-(r[0, j] * t.X + r[1, j] * t.Y + r[2, j] * t.Z), matrix[3, j], 13);
        }
    }

    /// <summary>
    /// The versor of a quaternion is the same map as the quaternion's own RotateVector, in every geometric space and also for
    /// a quaternion that is not a unit.
    /// </summary>
    [Theory]
    [InlineData(1e-6)]
    [InlineData(0.7)]
    [InlineData(3.1)]
    [InlineData(5.5)]
    public void QuaternionVersorsAgreeWithRotateVector(double angle)
    {
        var axis = LinFloat64Vector3D.Create(1, 2, -2) / 3;
        var unit = LinFloat64Quaternion.CreateFromAxisAngle(axis, LinFloat64PolarAngle.FromRadians(angle));
        var x = LinFloat64Vector3D.Create(0.3, -1.1, 2.0);
        var rotated = unit.RotateVector(x);
        var expected = DenseVector.OfArray([rotated.X, rotated.Y, rotated.Z]);
        var point = new[] { x.X, x.Y, x.Z };

        var canonical = CanonicalCGaGeometricSpace.Create(3);
        var witt = WittCGaGeometricSpace.Create(3);
        var pga = PGaGeometricSpace.Create(3);
        foreach (var q in new[] { unit, unit * 2.5 })
        {
            foreach (var versor in new[] { canonical.EuclideanRotationFromQuaternion3D(q), canonical.PGaEuclideanRotationFromQuaternion3D(q) })
                Assert.True((canonical.DecodeIpnsHyperSphereCenter(versor.MapSubspace(canonical.Point(point))) - expected).L2Norm() < 1e-13);
            foreach (var versor in new[] { witt.EuclideanRotationFromQuaternion3D(q), witt.PGaEuclideanRotationFromQuaternion3D(q) })
                Assert.True((witt.DecodeIpnsHyperSphereCenter(versor.MapSubspace(witt.Point(point))) - expected).L2Norm() < 1e-13);

            var matrix = pga.EuclideanRotationFromQuaternion3D(q).GetSimilarityMatrix();
            Assert.True((matrix.SubMatrix(0, 3, 0, 3) * DenseVector.OfArray(point) - expected).L2Norm() < 1e-13);
        }
    }
}
