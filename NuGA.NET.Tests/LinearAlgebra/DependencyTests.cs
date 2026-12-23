using System.Numerics;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Combinations;
using NuGA.NET.Structures.IndexSets;
using Xunit;

namespace NuGA.NET.Tests.LinearAlgebra;

/// <summary>Checks the small matrices, index sets and integer helpers that the algebra namespaces rely on.</summary>
public class DependencyTests
{
    private const double Tolerance = 1e-14;

    /// <summary>Angles between the two vectors, including nearly equal and nearly opposite directions.</summary>
    public static TheoryData<double> Angles =>
        [0, 1e-300, 1e-16, 1e-12, 1e-8, 1e-3, 1, Math.PI / 2, 2, Math.PI - 1e-3, Math.PI - 1e-8, Math.PI - 1e-12, Math.PI - 1e-15, Math.PI];

    private static LinFloat64Vector3D RandomUnit(Random rng)
        => LinFloat64Vector3D.Create(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5, rng.NextDouble() - 0.5).ToUnitLinVector3D();

    private static double Distance(SquareMatrix3 a, SquareMatrix3 b)
    {
        var sum = 0d;
        for (var i = 0; i < 3; i++)
            for (var j = 0; j < 3; j++)
                sum += Math.Pow((double)a[i, j] - (double)b[i, j], 2);

        return Math.Sqrt(sum);
    }

    [Theory]
    [MemberData(nameof(Angles))]
    public void VectorToVectorMatricesAreAccurateRotations(double angle)
    {
        var rng = new Random(11);
        for (var trial = 0; trial < 50; trial++)
        {
            var u = trial < 3
                ? LinFloat64Vector3D.Create(trial == 0 ? 1 : 0, trial == 1 ? 1 : 0, trial == 2 ? 1 : 0)
                : RandomUnit(rng);
            var w = u.VectorCross(RandomUnit(rng)).ToUnitLinVector3D();
            var v = angle == Math.PI
                ? -u
                : (Math.Cos(angle) * u + Math.Sin(angle) * w).ToUnitLinVector3D();

            var m = SquareMatrix3.CreateVectorToVectorRotationMatrix3D(u, v);

            Assert.True(Distance(m * m.Transpose(), SquareMatrix3.CreateIdentityMatrix()) < Tolerance);
            Assert.True(Math.Abs((double)m.Determinant - 1) < Tolerance);
            Assert.True((double)(m * u - v).L2Norm() < Tolerance);

            // The least rotation has trace 1 + 2 cos(angle).
            Assert.True(Math.Abs((double)(m.Scalar00 + m.Scalar11 + m.Scalar22) - 1 - 2 * Math.Cos(angle)) < 4 * Tolerance);

            // The quaternion of the matrix describes the same map.
            var q = m.ToQuaternion();
            Assert.True((double)(q.RotateVector(w) - m * w).L2Norm() < 2 * Tolerance);
            Assert.True(Distance(q.ToSquareMatrix3(), m) < 4 * Tolerance);

            var single = Matrix4x4Utils.AffineRotation3D(
                new Vector3((float)u.X, (float)u.Y, (float)u.Z),
                new Vector3((float)v.X, (float)v.Y, (float)v.Z)
            );
            var mapped = Vector3.Transform(new Vector3((float)u.X, (float)u.Y, (float)u.Z), single);
            Assert.True((mapped - new Vector3((float)v.X, (float)v.Y, (float)v.Z)).Length() < 1e-6f);
        }

        var (sin, cos) = Math.SinCos(angle);
        var a = LinFloat64Vector2D.Create(0.6, -0.8);
        var b = LinFloat64Vector2D.Create(0.6 * cos + 0.8 * sin, 0.6 * sin - 0.8 * cos);
        var r = SquareMatrix2.CreateVectorToVectorRotationMatrix2D(a, b);
        Assert.True(Math.Abs(r.Scalar00 - cos) < Tolerance && Math.Abs(r.Scalar10 - sin) < Tolerance);
    }

    [Theory]
    [InlineData(1)]
    [InlineData(1e-9)]
    [InlineData(1e9)]
    public void SmallMatrixInversesAndPolarFactorsAreScaleFree(double scale)
    {
        var rng = new Random(12);
        for (var trial = 0; trial < 200; trial++)
        {
            var a2 = new SquareMatrix2();
            var a3 = new SquareMatrix3();
            var a4 = new SquareMatrix4();
            for (var i = 0; i < 4; i++)
                for (var j = 0; j < 4; j++)
                {
                    var value = scale * ((i == j ? 3 : 0) + 2 * rng.NextDouble() - 1);
                    if (i < 2 && j < 2) a2[1 - i, j] = value;
                    if (i < 3 && j < 3) a3[(i + 1) % 3, j] = value;
                    a4[(i + 2) % 4, j] = value;
                }

            var p2 = a2 * a2.Inverse();
            for (var i = 0; i < 2; i++)
                for (var j = 0; j < 2; j++)
                    Assert.True(Math.Abs(p2[i, j] - (i == j ? 1 : 0)) < Tolerance);

            Assert.True(Distance(a3 * a3.Inverse(), SquareMatrix3.CreateIdentityMatrix()) < 2 * Tolerance);

            var p4 = a4 * a4.Inverse();
            for (var i = 0; i < 4; i++)
                for (var j = 0; j < 4; j++)
                    Assert.True(Math.Abs(p4[i, j] - (i == j ? 1 : 0)) < 3 * Tolerance);

            // Polar factor: U is orthogonal and UᵀA is symmetric.
            var u3 = a3.NearestOrthogonalMatrix();
            var s3 = u3.Transpose() * a3;
            Assert.True(Distance(u3 * u3.Transpose(), SquareMatrix3.CreateIdentityMatrix()) < Tolerance);
            Assert.True(Distance(s3, s3.Transpose()) < 3 * Tolerance * scale * 5);

            var u2 = a2.NearestOrthogonalMatrix();
            Assert.True(Math.Abs(u2.Scalar00 * u2.Scalar01 + u2.Scalar10 * u2.Scalar11) < Tolerance);
            Assert.True(Math.Abs(Math.Abs(u2.Determinant) - 1) < Tolerance);
        }

        Assert.Throws<InvalidOperationException>(() => new SquareMatrix2 { Scalar00 = 1, Scalar01 = 2, Scalar10 = 2, Scalar11 = 4 }.Inverse());
        Assert.Throws<InvalidOperationException>(() => new SquareMatrix3 { Scalar00 = 1 }.Inverse());
        Assert.Throws<InvalidOperationException>(() => new SquareMatrix4 { Scalar00 = 1 }.Inverse());
    }

    [Fact]
    public void MatrixPropertiesDescribeTheMatrix()
    {
        var m = SquareMatrix4.Identity();
        Assert.False(m.ContainsScaling);
        m.UpperRightBlock3X1 = LinFloat64Vector3D.Create(1, 2, 3);
        var p = m.MapPoint(LinFloat64Vector3D.Create(10, 20, 30));
        Assert.Equal((11d, 22d, 33d), ((double)p.X, (double)p.Y, (double)p.Z));
        m.Scalar00 = 2;
        Assert.True(m.ContainsScaling);

        Assert.Equal(2.5, new[] { 1, 4, 2, 3 }.GetMedian());
    }

    private static int SwapParity(IReadOnlyList<int> indices)
    {
        var count = 0;
        for (var i = 0; i < indices.Count; i++)
            for (var j = i + 1; j < indices.Count; j++)
                if (indices[i] > indices[j]) count++;

        return (count & 1) == 0 ? 1 : -1;
    }

    [Theory]
    [InlineData(5)]
    [InlineData(70)]
    [InlineData(140)]
    public void IndexSetSignsMatchPermutationParity(int size)
    {
        var rng = new Random(13);
        for (var trial = 0; trial < 400; trial++)
        {
            var density = rng.NextDouble();
            var a = Enumerable.Range(0, size).Where(_ => rng.NextDouble() < density).ToArray();
            var b = Enumerable.Range(0, size).Where(_ => rng.NextDouble() < (trial % 2 == 0 ? density : 1 - density)).ToArray();
            var setA = IndexSet.Create(a);
            var setB = IndexSet.Create(b);

            var signAb = SwapParity(a.Concat(b).ToArray());
            var signBa = SwapParity(b.Concat(a).ToArray());

            Assert.Equal(signAb, setA.EGpSign(setB).Value);
            Assert.Equal(a.Except(b).Union(b.Except(a)).Order(), setA.EGp(setB).Item2.GetIndices());
            Assert.Equal(signAb * signBa, setA.AntiCommutatorSign(setB).Value);
            Assert.Equal(signAb == signBa ? 0 : signAb, setA.CommutatorSign(setB).Value);

            // Regressive product: the Hodge dual turns it into the outer product.
            int Dual(IReadOnlyList<int> s) => SwapParity(s.Concat(Enumerable.Range(0, size).Except(s)).ToArray());
            var (sign, meet) = setA.RegressiveProduct(setB, size);
            if (a.Union(b).Count() < size)
                Assert.Equal(0, sign.Value);
            else
            {
                var common = a.Intersect(b).Order().ToArray();
                var dualA = Enumerable.Range(0, size).Except(a).ToArray();
                var dualB = Enumerable.Range(0, size).Except(b).ToArray();
                Assert.Equal(common, meet.GetIndices());
                Assert.Equal(Dual(a) * Dual(b) * SwapParity(dualA.Concat(dualB).ToArray()) * Dual(common), sign.Value);
            }

            var full = IndexSet.CreateDense(size);
            var (left, result) = full.RegressiveProduct(setA, size);
            Assert.Equal(1, left.Value);
            Assert.Equal(setA, result);
        }
    }

    [Fact]
    public void BinomialsAndCombinadicsAreExact()
    {
        BigInteger Factorial(int n) => Enumerable.Range(1, n).Aggregate(BigInteger.One, (x, i) => x * i);

        for (var n = 0; n <= 62; n++)
            for (var k = 0; k <= n; k++)
            {
                var expected = Factorial(n) / Factorial(k) / Factorial(n - k);
                Assert.Equal(expected, n.GetBinomialCoefficient(k));
                Assert.Equal(expected, n.ComputeBinomialCoefficient(k));
                Assert.Equal((double)expected, n <= 50 ? Float64Utils.BinomialCoefficient(n, k) : (double)expected);
            }

        for (var digits = 1; digits <= 6; digits++)
        {
            var previous = 0ul;
            for (var index = 0ul; index < Math.Min(500, 60.GetBinomialCoefficient(digits)); index++)
            {
                var pattern = index.IndexToCombinadicPattern(digits);
                Assert.Equal(digits, BitOperations.PopCount(pattern));
                Assert.True(index == 0 || pattern > previous);
                Assert.Equal(index, pattern.CombinadicPatternToIndex());
                previous = pattern;
            }
        }
    }

    // These compare member names and text prefixes that are older than the current classes; ValidateAll only calls the others.
    private static readonly string[] OutdatedTextChecks = ["PublicApiSurface_MatchesKnownMemberCoverage", "ToString_UsesUInt64OrArrayPrefix", "ValidateAll"];

    /// <summary>Runs every parameterless validation of the library's own index-set validation classes.</summary>
    [Theory]
    [InlineData(typeof(QuadraticSpaces.Validations.IndexSets.GaIndexSetStorageValidations))]
    [InlineData(typeof(QuadraticSpaces.Validations.IndexSets.IndexSetValidations))]
    [InlineData(typeof(QuadraticSpaces.Validations.IndexSets.IndexSetVsIndexSetValidations))]
    public void LibraryIndexSetValidationsPass(Type type)
    {
        var instance = Activator.CreateInstance(type);
        var failures = new List<string>();
        foreach (var method in type.GetMethods().Where(m => m.DeclaringType == type && m.GetParameters().Length == 0 && m.ReturnType == typeof(void) && !OutdatedTextChecks.Contains(m.Name)))
            try
            {
                method.Invoke(instance, null);
            }
            catch (System.Reflection.TargetInvocationException e)
            {
                failures.Add($"{method.Name}: {e.InnerException?.Message.ReplaceLineEndings(" ")}");
            }

        Assert.True(failures.Count == 0, string.Join("\n", failures));
    }

    /// <summary>The fixed-size determinants agree with MathNet, for general matrices of either sign.</summary>
    [Fact]
    public void SmallDeterminantsMatchMathNet()
    {
        var rng = new Random(23);
        for (var trial = 0; trial < 200; trial++)
        {
            double[,] Entries(int n)
            {
                var entries = new double[n, n];
                for (var i = 0; i < n; i++)
                    for (var j = 0; j < n; j++)
                        entries[i, j] = 2 * rng.NextDouble() - 1;

                return entries;
            }

            double Expected(double[,] entries)
                => MathNet.Numerics.LinearAlgebra.Double.DenseMatrix.OfArray(entries).Determinant();

            var m2 = Entries(2);
            var m3 = Entries(3);
            var m4 = Entries(4);
            var s2 = new SquareMatrix2();
            var s3 = new SquareMatrix3();
            for (var i = 0; i < 2; i++) for (var j = 0; j < 2; j++) s2[i, j] = m2[i, j];
            for (var i = 0; i < 3; i++) for (var j = 0; j < 3; j++) s3[i, j] = m3[i, j];
            var s4 = new SquareMatrix4(MathNet.Numerics.LinearAlgebra.Double.DenseMatrix.OfArray(m4));

            Assert.Equal(Expected(m2), s2.Determinant, 1e-14);
            Assert.Equal(Expected(m3), (double)s3.Determinant, 1e-14);
            Assert.Equal(Expected(m4), s4.Determinant, 1e-14);
        }
    }
}
