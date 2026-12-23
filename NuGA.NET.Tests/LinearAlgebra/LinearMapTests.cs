using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Rotation;
using NuGA.NET.LinearAlgebra.LinearMaps.Space4D;
using NuGA.NET.LinearAlgebra.LinearMaps.Space4D.Rotation;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Composers;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Reflection;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Rotation;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Scaling;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;
using Xunit;

namespace NuGA.NET.Tests.LinearAlgebra;

/// <summary>
/// Checks rotations, reflections, scalings and their decompositions against dense matrices,
/// including angles near 0 and π and matrices with repeated eigenvalues.
/// </summary>
public class LinearMapTests
{
    private const double Tolerance = 2e-14;

    private static readonly double[] SmallAngles = [0, 1e-16, 1e-12, 1e-9, 1e-8, 1e-6, 1e-3, 0.5, 1.5];

    private static Matrix<double> RandomOrthogonal(Random rng, int n)
        => Matrix<double>.Build.Dense(n, n, (_, _) => 2 * rng.NextDouble() - 1).QR().Q;

    /// <summary>Q D Qᵀ with rotation blocks for the given angles, then the given diagonal entries.</summary>
    private static Matrix<double> Canonical(Random rng, double[] angles, params double[] diagonal)
    {
        var n = 2 * angles.Length + diagonal.Length;
        var d = Matrix<double>.Build.Dense(n, n);

        for (var k = 0; k < angles.Length; k++)
        {
            var (s, c) = Math.SinCos(angles[k]);
            d[2 * k, 2 * k] = d[2 * k + 1, 2 * k + 1] = c;
            d[2 * k + 1, 2 * k] = s;
            d[2 * k, 2 * k + 1] = -s;
        }

        for (var k = 0; k < diagonal.Length; k++)
            d[2 * angles.Length + k, 2 * angles.Length + k] = diagonal[k];

        var q = RandomOrthogonal(rng, n);
        return q * d * q.Transpose();
    }

    private static void AssertNear(Matrix<double> expected, Matrix<double> actual, double tolerance = Tolerance)
        => Assert.True((expected - actual).FrobeniusNorm() <= tolerance * Math.Max(1, expected.FrobeniusNorm()),
            $"error {(expected - actual).FrobeniusNorm()}\n{expected}{actual}");

    private static void AssertNear(LinFloat64Vector3D expected, LinFloat64Vector3D actual, double tolerance = Tolerance)
        => Assert.True(LinFloat64Vector3DUtils.L2Norm(expected - actual) <= tolerance, $"{expected} / {actual}");

    private static void AssertNear(LinFloat64Vector4D expected, LinFloat64Vector4D actual, double tolerance = Tolerance)
        => Assert.True(LinFloat64Vector4DUtils.L2Norm(expected - actual) <= tolerance, $"{expected} / {actual}");

    private static void AssertNear(LinFloat64Vector expected, LinFloat64Vector actual, double tolerance = Tolerance)
        => Assert.True((expected - actual).L2Norm() <= tolerance, $"{expected} / {actual}");

    private static SquareMatrix3 To3(Matrix<double> m)
    {
        var r = SquareMatrix3.CreateIdentityMatrix();
        for (var i = 0; i < 3; i++) for (var j = 0; j < 3; j++) r[i, j] = m[i, j];
        return r;
    }

    private static SquareMatrix4 To4(Matrix<double> m)
    {
        var r = SquareMatrix4.Identity();
        for (var i = 0; i < 4; i++) for (var j = 0; j < 4; j++) r[i, j] = m[i, j];
        return r;
    }

    public static IEnumerable<object[]> SpecialSpectra()
    {
        double[] angleValues = [0, 1e-15, 1e-9, 1e-7, 1e-4, 0.3, 1.0, Math.PI / 2, Math.PI - 1.0, 2.5, Math.PI - 1e-4, Math.PI - 1e-7, Math.PI - 1e-9, Math.PI];

        foreach (var a in angleValues)
        foreach (var b in angleValues)
            yield return [new[] { a, b }];

        yield return [new[] { 1.0, 1.0, 1.0 }];
        yield return [new[] { 1.0, Math.PI - 1.0, 1.0, Math.PI - 1.0 }];
        yield return [new[] { 1.2, 1.2 + 1e-9, 1.2 + 1e-5, 1.9 }];
        yield return [new[] { 0.1, 0.1 + 1e-9, Math.PI - 0.1, Math.PI, Math.PI }];
        yield return [new[] { 0.0, 0.4, 0.8, 1.2, 1.4, 1.6, 2.0, 2.4, 2.8, 3.1 }];
    }

    [Theory]
    [MemberData(nameof(SpecialSpectra))]
    public void OrthogonalMatrixSequences(double[] angles)
    {
        var rng = new Random(5);

        foreach (var diagonal in new double[][] { [], [1], [-1], [1, -1], [-1, -1, 1] })
        {
            var m = Canonical(rng, angles, diagonal);
            var n = m.RowCount;

            var sequence = LinFloat64OrthogonalLinearMapSequence.CreateFromMatrix(m);
            AssertNear(m, sequence.ToMatrix(n, n));
            Assert.True(sequence.IsNearOrthogonalMapsSequence(1e-12));
            AssertNear(m.Transpose(), sequence.GetInverseMap().ToMatrix(n, n));

            var reflections = LinFloat64HyperPlaneNormalReflectionSequence.CreateFromReflectionMatrix(m);
            AssertNear(m, reflections.ToMatrix(n, n));

            if (diagonal.Count(d => d < 0) % 2 == 0)
                AssertNear(m, LinFloat64PlanarRotationSequence.CreateFromRotationMatrix(m).ToMatrix(n, n));

            AssertNear(m, m.GetVectorDirectionalScalingSequence().ToMatrix(n, n), 1e-13);

            if (n == 4)
            {
                var m4 = To4(m);
                AssertNear(m, LinFloat64OrthogonalLinearMapSequence4D.CreateFromMatrix(m4).ToMatrix());
                AssertNear(m, m4.GetHyperPlaneNormalReflectionSequence().ToMatrix());
                AssertNear(m, m4.GetVectorToVectorRotationSequence4D().ToMatrix());
            }
        }
    }

    [Fact]
    public void OrthogonalMatrices3D()
    {
        var rng = new Random(6);

        foreach (var small in SmallAngles)
        foreach (var angle in new[] { small, Math.PI - small })
        foreach (var last in new[] { 1d, -1d })
        {
            var m = Canonical(rng, [angle], last);
            var m3 = To3(m);

            AssertNear(m, LinFloat64OrthogonalLinearMapSequence3D.CreateFromMatrix(m3).ToMatrix());
            AssertNear(m, m3.GetHyperPlaneNormalReflectionSequence().ToMatrix());

            if (last > 0)
                AssertNear(m, m3.GetPlanarRotation3D().ToMatrix());
        }
    }

    [Fact]
    public void GeneralMatricesAsScalingSequences()
    {
        var rng = new Random(7);

        for (var n = 2; n <= 7; n++)
        {
            var m = Matrix<double>.Build.Dense(n, n, (_, _) => 2 * rng.NextDouble() - 1);
            AssertNear(m, m.GetVectorDirectionalScalingSequence().ToMatrix(n, n), 5e-14);

            var s = m + m.Transpose();
            AssertNear(s, s.GetVectorDirectionalScalingSequence().ToMatrix(n, n), 5e-14);
        }
    }

    [Fact]
    public void Rotations3D()
    {
        var rng = new Random(8);

        foreach (var small in SmallAngles)
        foreach (var opposite in new[] { false, true })
        for (var trial = 0; trial < 20; trial++)
        {
            var q = RandomOrthogonal(rng, 3);
            var u = q.Column(0).ToLinVector3D();
            var w = q.Column(1).ToLinVector3D();
            var v = Math.Cos(small) * u + Math.Sin(small) * w;
            if (opposite) v = -v;

            foreach (var shortArc in new[] { true, false })
            {
                var r = LinFloat64PlanarRotation3D.CreateFromRotatedVector(3 * u, 5 * v, shortArc);
                AssertNear(v, r.MapVector(u));
                AssertNear(u, r.GetInverseRotation().MapVector(v));
                Assert.True(r.BasisVector1.IsNearOrthonormalWith(r.BasisVector2, 1e-14));

                var m = r.ToMatrix();
                AssertNear(Matrix<double>.Build.DenseIdentity(3), m * m.Transpose());
                AssertNear(m, r.GetQuaternion().ToSquareMatrix3() is var qm ? Matrix<double>.Build.Dense(3, 3, (i, j) => qm[i, j]) : null!);
            }

            var x = LinFloat64Vector3D.Create(rng.NextDouble(), rng.NextDouble(), rng.NextDouble());
            var rotation = LinFloat64PlanarRotation3D.CreateFromOrthonormalVectors(u, w, rng.GetPolarAngle());

            foreach (var aligned in new[] { rotation.AlignBasisVector1(x), rotation.AlignBasisVector2(x) })
                AssertNear(rotation.ToMatrix(), aligned.ToMatrix());

            var projection = rotation.GetVectorProjection(x).ToUnitLinVector3D();
            AssertNear(projection, rotation.AlignBasisVector1(x).BasisVector1);
            AssertNear(projection, rotation.AlignBasisVector2(x).BasisVector2);

            var target = LinFloat64PlanarRotation3D.CreateFromSpanningVectors(v, x, rng.GetPolarAngle());
            AssertNear(rotation.ToMatrix(), rotation.InterpolateTo(target, 0d).ToMatrix(), 1e-13);
            AssertNear(target.ToMatrix(), rotation.InterpolateTo(target, 1d).ToMatrix(), 1e-13);

            var alignment = rotation.GetBasisAlignmentRotationTo(target);
            AssertNear(target.BasisVector1, alignment.MapVector(rotation.BasisVector1), 1e-13);
            AssertNear(target.BasisVector2, alignment.MapVector(rotation.BasisVector2), 1e-13);
        }
    }

    [Fact]
    public void Rotations4D()
    {
        var rng = new Random(9);
        LinFloat64Vector4D[] axes = [LinFloat64Vector4D.E1, LinFloat64Vector4D.E2, LinFloat64Vector4D.E3, LinFloat64Vector4D.E4];

        foreach (var small in SmallAngles)
        foreach (var opposite in new[] { false, true })
        for (var trial = 0; trial < 20; trial++)
        {
            var axis = trial % 4;
            var u = trial % 3 == 0 ? RandomOrthogonal(rng, 4).Column(0).ToArray().ToLinVector4D() : axes[axis];
            var g = RandomOrthogonal(rng, 4).Column(1).ToArray().ToLinVector4D();
            var w = (g - g.VectorDot(u) * u).ToUnitLinVector4D();
            var v = Math.Cos(small) * u + Math.Sin(small) * w;
            if (opposite) v = -v;

            var rotations = new List<LinFloat64VectorToVectorRotationBase4D> { LinFloat64VectorToVectorRotation4D.Create(u, v) };

            if (trial % 3 != 0)
                rotations.Add(new LinFloat64AxisToVectorRotation4D(axis, false, v));

            foreach (var r in rotations)
            {
                AssertNear(v, r.MapVector(u));
                CheckRotation4D(r, u, v);
            }

            if (trial % 3 != 0)
            {
                var toAxis = LinFloat64VectorToAxisRotation4D.Create(v, axis, false);
                AssertNear(u, toAxis.MapVector(v));
                CheckRotation4D(toAxis, v, u);
            }

            var angle = rng.GetPolarAngle();
            if (trial == 0) angle = LinFloat64PolarAngle.Angle180;
            var turn = LinFloat64VectorToVectorRotation4D.Create(u, w, angle);
            AssertNear(angle.CosValue * u + angle.SinValue * w, turn.MapVector(u));
            AssertNear(angle.CosValue * w - angle.SinValue * u, turn.MapVector(w));
        }

        AssertNear(-LinFloat64Vector4D.E1, LinFloat64Vector4D.E1.CreateSimpleVectorToVectorRotation(-LinFloat64Vector4D.E1).MapVector(LinFloat64Vector4D.E1));
    }

    private static void CheckRotation4D(LinFloat64VectorToVectorRotationBase4D r, LinFloat64Vector4D u, LinFloat64Vector4D v)
    {
        var id = Matrix<double>.Build.DenseIdentity(4);
        var m = r.ToMatrix();

        AssertNear(id, m * m.Transpose());
        AssertNear(id, m * r.GetVectorRotationInverse().ToMatrix());
        AssertNear(m, r.ToHyperPlaneReflectionSequence().ToMatrix());
        AssertNear(m, LinFloat64VectorToVectorRotationSequence4D.Create(r).ToMatrix());

        var middle = r.GetMiddleUnitVector();
        AssertNear(middle, r.GetRotatedSourceVector(r.Angle.HalfPolarAngle()));

        var x = LinFloat64Vector4D.E1 + 0.5 * LinFloat64Vector4D.E3;
        AssertNear(r.MapVector(r.ProjectOnRotationPlane(x)), r.MapVectorProjection(x));
        AssertNear(r.MapVector(x) - x, r.MapVectorProjection(x) - r.ProjectOnRotationPlane(x));

        double[] array = [x.X, x.Y, x.Z, x.W];
        AssertNear(r.MapVector(x), LinFloat64VectorToVectorRotationSequence4D.Create(r).MapVectorInPlace(array).ToLinVector4D());
    }

    [Theory]
    [InlineData(3)]
    [InlineData(5)]
    [InlineData(8)]
    public void RotationsND(int n)
    {
        var rng = new Random(n);
        var id = Matrix<double>.Build.DenseIdentity(n);

        foreach (var small in SmallAngles)
        foreach (var opposite in new[] { false, true })
        for (var trial = 0; trial < 10; trial++)
        {
            var q = RandomOrthogonal(rng, n);
            var u = q.Column(0).ToLinVector();
            var w = q.Column(1).ToLinVector();
            var v = u * Math.Cos(small) + w * Math.Sin(small);
            if (opposite) v = -v;

            var r = LinFloat64VectorToVectorRotation.CreateFromRotatedVector(u * 2, v * 7);
            AssertNear(v, r.MapVector(u));
            AssertNear(id, r.ToMatrix(n, n) * r.ToMatrix(n, n).Transpose());
            AssertNear(id, r.ToMatrix(n, n) * r.GetInverseRotation().ToMatrix(n, n));
            AssertNear(r.ToMatrix(n, n), r.ToHyperPlaneReflectionSequence().ToMatrix(n, n));

            var x = RandomOrthogonal(rng, n).Column(0).ToLinVector();
            var aligned1 = r.AlignBasisVector1(x);
            var aligned2 = r.AlignBasisVector2(x);
            var projection = r.GetVectorProjection(x).ToUnitLinVector();
            AssertNear(r.ToMatrix(n, n), aligned1.ToMatrix(n, n));
            AssertNear(projection, aligned1.BasisVector1, 1e-13);
            AssertNear(projection, aligned2.BasisVector2, 1e-13);

            var target = LinFloat64VectorToVectorRotation.CreateFromSpanningVectors(v, x, rng.GetPolarAngle());
            var (r1, r2) = r.GetBasisAlignmentRotationTo(target);
            AssertNear(target.BasisVector1, r2.MapVector(r1.MapVector(r.BasisVector1)), 1e-13);
            AssertNear(target.BasisVector2, r2.MapVector(r1.MapVector(r.BasisVector2)), 1e-13);
            AssertNear(r.ToMatrix(n, n), r.InterpolateTo(target, 0d).ToMatrix(n, n), 1e-13);
            AssertNear(target.ToMatrix(n, n), r.InterpolateTo(target, 1d).ToMatrix(n, n), 1e-13);
        }

        // Opposite bases
        var a = LinFloat64VectorToVectorRotation.CreateFromOrthonormalVectors(0.ToLinVector(), 1.ToLinVector(), 0.3.RadiansToPolarAngle());
        var b = LinFloat64VectorToVectorRotation.CreateFromOrthonormalVectors(-0.ToLinVector(), -1.ToLinVector(), 0.3.RadiansToPolarAngle());
        var c = LinFloat64VectorToVectorRotation.CreateFromOrthonormalVectors(0.ToLinVector(), -1.ToLinVector(), 0.3.RadiansToPolarAngle());

        foreach (var target in new[] { b, c })
            AssertNear(target.ToMatrix(n, n), a.InterpolateTo(target, 1d).ToMatrix(n, n));
    }

    [Fact]
    public void BasisToVectorRotationsND()
    {
        var rng = new Random(10);
        const int n = 5;

        foreach (var small in SmallAngles)
        foreach (var opposite in new[] { false, true })
        for (var k = 0; k < n; k++)
        {
            var e = k.ToLinVector();
            var g = RandomOrthogonal(rng, n).Column(0).ToLinVector();
            var w = (g - e * g.ESp(e)).ToUnitLinVector();
            var v = e * Math.Cos(small) + w * Math.Sin(small);
            if (opposite) v = -v;

            var m = LinFloat64UnilinearMapUtils.CreateBasisToVectorRotationMap(k, v, n).ToMatrix(n, n);
            AssertNear(v, m.Column(k).ToLinVector());
            AssertNear(Matrix<double>.Build.DenseIdentity(n), m * m.Transpose());

            var t = LinFloat64UnilinearMapUtils.CreateVectorToBasisRotationMap(v, k, n);
            AssertNear(e, t.MapVector(v));
        }
    }

    [Fact]
    public void MatrixMapsAndScalings()
    {
        var rng = new Random(11);
        const int n = 4;
        var m = Canonical(rng, [0.4, 1.3]);
        var rotation = LinFloat64PlanarRotationSequence.CreateFromRotationMatrix(m);
        var matrixRotation = LinFloat64MatrixRotation.CreateFromRotation(rotation, n);

        AssertNear(m, matrixRotation.ToMatrix(n, n));
        Assert.Equal(6, matrixRotation.ToMatrix(6, 5).RowCount);
        Assert.False(matrixRotation.IsNearIdentity());
        Assert.True(LinFloat64MatrixRotation.CreateFromRotation(LinFloat64PlanarRotationSequence.Create(n), n).IsIdentity());

        var scaling = LinFloat64AxisDirectionalScaling.Create(n, 1e-20, 1);
        Assert.Equal(1e-20, scaling.MapVector(1.ToLinVector())[1]);

        var sparse = new Dictionary<int, double> { [1] = 1, [3] = 1 };
        var directional = sparse.CreateDirectionalScaling(-1);
        AssertNear(-3.ToLinVector(), directional.MapVector(1.ToLinVector()));

        // Sequences accept rotations and reflections that use only the first dimensions
        var sequence = LinFloat64PlanarRotationSequence.Create(6).AppendMap(rotation[0]);
        AssertNear(5.ToLinVector(), sequence.MapVector(5.ToLinVector()));

        var composer = LinFloat64UnilinearMapComposerUtils.CreateLinUnilinearMapComposer();
        composer.SubtractColumnTerms(1, [new KeyValuePair<NuGA.NET.LinearAlgebra.Basis.LinBasisVector, double>(NuGA.NET.LinearAlgebra.Basis.LinBasisVector.Positive(0), 2d)]);
        Assert.Equal(-2d, composer.GetMap().ToMatrix(2, 2)[0, 1]);
    }

    [Fact]
    public void RandomSequences()
    {
        var rng = new Random(12);

        for (var count = 1; count <= 4; count++)
        {
            var s = LinFloat64OrthogonalLinearMapSequence4D.CreateRandomOrthogonal(rng, count);
            var m = s.ToMatrix();
            AssertNear(Matrix<double>.Build.DenseIdentity(4), m * m.Transpose());
            AssertNear(m.Transpose(), s.GetInverseMap().ToMatrix());
            Assert.Equal(count % 2 == 1, m.Determinant() < 0);
        }

        var composer = NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Composers.LinFloat64RotationComposer3D.Create();
        var product = Matrix<double>.Build.DenseIdentity(3);

        for (var i = 0; i < 4; i++)
        {
            var q = RandomOrthogonal(rng, 3);
            var r = LinFloat64PlanarRotation3D.CreateFromOrthonormalVectors(q.Column(0).ToLinVector3D(), q.Column(1).ToLinVector3D(), rng.GetPolarAngle());
            composer.AppendRotation(r);
            product = r.ToMatrix() * product;
        }

        AssertNear(product, composer.GetRotation().ToMatrix());
        AssertNear(product.Transpose(), composer.GetInverseRotation().ToMatrix());
        AssertNear(product, composer.ToHyperPlaneReflectionSequence().ToMatrix());
    }
}
