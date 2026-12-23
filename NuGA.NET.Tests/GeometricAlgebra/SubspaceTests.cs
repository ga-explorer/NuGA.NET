using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Euclidean2D;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.GeometricAlgebra.Spaces.Conformal;
using NuGA.NET.GeometricAlgebra.Subspaces;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using Xunit;

namespace NuGA.NET.Tests.GeometricAlgebra;

/// <summary>Checks blades, normals, orthogonalization, subspaces and the conformal space.</summary>
public class SubspaceTests
{
    private static readonly XGaFloat64EuclideanProcessor Ga = XGaFloat64Processor.Euclidean;

    private static XGaFloat64Vector RandomVector(XGaFloat64Processor processor, Random rng, int n)
        => processor.Vector(Enumerable.Range(0, n).Select(_ => 2 * rng.NextDouble() - 1).ToArray());

    private static void AssertNear(XGaFloat64Multivector expected, XGaFloat64Multivector actual, double tolerance = 1e-13)
        => Assert.True(
            (expected - actual).EMagnitude() <= tolerance * Math.Max(1, expected.EMagnitude()),
            $"error {(expected - actual).EMagnitude()}\n{expected}\n{actual}"
        );

    [Theory]
    [InlineData(0, 0)]
    [InlineData(1, 0)]
    [InlineData(0, 1)]
    [InlineData(2, 1)]
    public void NormalVectors(int q, int r)
    {
        var rng = new Random(1);
        var processor = XGaFloat64Processor.Create(q, r);

        var vectors = Enumerable
            .Range(0, 30)
            .Select(i => RandomVector(processor, rng, 1 + i % 6))
            .Append(processor.VectorTerm(0))
            .Append(processor.VectorTerm(3, 1e-9) + processor.VectorTerm(4, 1))
            .Append(processor.VectorTerm(1) + processor.VectorTerm(2));

        foreach (var v in vectors)
        {
            var normal = v.GetUnitNormalVector();
            Assert.Equal(0d, v.Sp(normal), 15);
            Assert.Equal(1d, Math.Abs(normal.SpSquared()), 14);

            normal = v.GetEUnitNormalVector();
            Assert.Equal(0d, v.ESp(normal), 15);
            Assert.Equal(1d, normal.ESpSquared(), 14);
        }
    }

    [Theory]
    [InlineData(0)]
    [InlineData(1)]
    public void BladeFactorization(int q)
    {
        var rng = new Random(2);
        var processor = XGaFloat64Processor.Create(q, 0);

        for (var grade = 2; grade <= 5; grade++)
        {
            var blade = Enumerable.Range(0, grade).Select(_ => RandomVector(processor, rng, 6)).Op(processor).GetKVectorPart(grade);
            Assert.True(blade.IsNearBlade());
            Assert.True(blade.Times(1e-20).IsNearBlade());

            foreach (var factors in new[] { blade.BladeToVectors(), blade.BladeToVectors(0, 1, 2, 3, 4, 5) })
            {
                Assert.Equal(grade, factors.Count);
                AssertNear(blade.DivideByEMagnitude(), factors.Op(processor).Times(Math.Sign(factors.Op(processor).ESp(blade) * blade.ESpSquared())));
            }
        }

        var plane = RandomVector(processor, rng, 4).Op(RandomVector(processor, rng, 4));
        for (var i = 0; i < 6; i++)
        {
            var (e1, e2) = plane.GetVectorBasis(i);
            AssertNear(plane, e1.Op(e2));
        }

        AssertNear(plane, XGaFloat64SimpleBivector.FromBivector(plane).ToBivector());

        var e = Enumerable.Range(0, 6).Select(i => processor.VectorTerm(i)).ToArray();
        Assert.False((e[0].Op(e[1]) + e[2].Op(e[3])).IsNearBlade());
        Assert.False((e[0].Op(e[1]).Op(e[2]) + e[3].Op(e[4]).Op(e[5])).GetKVectorPart(3).IsNearBlade());
        Assert.False((1e-20 * (e[0].Op(e[1]) + e[2].Op(e[3]))).IsNearBlade());
    }

    [Theory]
    [InlineData(0)]
    [InlineData(1)]
    public void GramSchmidtIsOrthogonalForNearlyDependentVectors(int q)
    {
        var rng = new Random(3);
        var processor = XGaFloat64Processor.Create(q, 0);
        var v = RandomVector(processor, rng, 6);
        var input = Enumerable.Range(0, 4).Select(_ => v + 1e-6 * RandomVector(processor, rng, 6)).ToArray();

        foreach (var unit in new[] { true, false })
        {
            var output = input.ApplyGramSchmidt(unit);
            Assert.Equal(4, output.Count);

            for (var i = 0; i < 4; i++)
            for (var j = 0; j < i; j++)
                Assert.True(Math.Abs(output[i].Sp(output[j])) <= 1e-13 * output[i].EMagnitude() * output[j].EMagnitude());

            // The first vectors span the same subspaces
            Assert.True(input[0].Op(output[0]).EMagnitude() < 1e-15);
            Assert.True(input[0].Op(input[1]).DivideByEMagnitude().Op(output[1].DivideByEMagnitude()).EMagnitude() < 1e-9);
        }

        var result = new XGaFloat64VectorListOrthonormalizer { Euclidean = false }.Orthonormalize(input);
        Assert.Equal(4, result.Rank);
        Assert.True(result.MaxOrthogonalityError < 1e-13);
        Assert.True(input.Append(input[0]).ApplyGramSchmidt(true).Count == 4);
    }

    [Fact]
    public void SubspaceContainmentIsScaleInvariant()
    {
        var rng = new Random(4);
        var a = RandomVector(Ga, rng, 5);
        var b = RandomVector(Ga, rng, 5);
        var c = RandomVector(Ga, rng, 5);

        foreach (var scale in new[] { 1e-15, 1, 1e15 })
        {
            var subspace = a.Op(b).ToSubspace();
            Assert.True(subspace.Contains(scale * (2 * a - b), true));
            Assert.False(subspace.Contains(scale * c, true));
            Assert.True(a.Op(b).Op(c).ToSubspace().Contains(scale * (a - b).Op(c + a), true));
        }
    }

    [Fact]
    public void ClusteringIndexKeepsSmallEigenvalues()
    {
        // The eigenvalues are +/- 1i and +/- 1e-9i
        var bivector = Ga.BivectorTerm(0, 1, 1d) + Ga.BivectorTerm(2, 3, 1e-9);

        Assert.Equal(1d, bivector.GetClusteringIndex() / 2e-9, 6);
    }

    [Fact]
    public void Euclidean2DInverse()
    {
        var mv = Ega2Multivector.Create(1, 2, -3, 0.5);

        foreach (var product in new[] { mv.Gp(mv.Inverse()), mv.Inverse().Gp(mv) })
        {
            Assert.Equal(1d, product.Scalar0, 14);
            Assert.Equal(0d, product.Scalar1, 14);
            Assert.Equal(0d, product.Scalar2, 14);
            Assert.Equal(0d, product.Scalar12, 14);
        }

        Assert.Equal(-3d, mv.Reverse().Scalar2);
        Assert.Equal(3d, mv.GradeInvolution().Scalar2);
        Assert.Equal(3d, mv.CliffordConjugate().Scalar2);
    }

    [Fact]
    public void BladeVectorProductSigns()
    {
        for (var a = 0; a < 32; a++)
        for (var i = 0; i < 5; i++)
            Assert.Equal(
                new ReferenceAlgebra(5, 0, 0).BasisProductSign(a, 1 << i) < 0,
                XGaBasisBladeUtils.IsNegativeBladeBladeEGp((NuGA.NET.Structures.IndexSets.IndexSet)a, (NuGA.NET.Structures.IndexSets.IndexSet)(1 << i))
            );
    }

    [Fact]
    public void RowsAndColumnsOfMatrices()
    {
        var array = new double[,] { { 1, 2, 3 }, { 4, 5, 6 } };
        var matrix = Matrix<double>.Build.DenseOfArray(array);

        AssertNear(Ga.Vector(4, 5, 6), array.RowToXGaVector(1));
        AssertNear(Ga.Vector(4, 5, 6), matrix.RowToXGaVector(1, Ga));
        AssertNear(Ga.Vector(3, 6), array.ColumnToXGaVector(2));
        AssertNear(Ga.Vector(3, 6), matrix.ColumnToXGaVector(2, Ga));
    }

    [Fact]
    public void ConformalElementsContainTheirPoints()
    {
        var rng = new Random(5);
        var space = XGaFloat64ConformalSpace.Create(5);
        var points = Enumerable.Range(0, 4).Select(_ => RandomVector(Ga, rng, 3)).ToArray();

        // The sphere through 4 points
        var sphere = space.CreateOpnsHyperSphere(points).ToIpnsHyperSphere();

        foreach (var p in points)
        {
            Assert.Equal(0d, sphere.Vector.Sp(space.CreateIpnsPoint(p).Vector), 13);
            Assert.Equal(sphere.GetRadius(), (p - sphere.GetCenter()).EMagnitude(), 10);
        }

        var sphere1 = space.CreateIpnsHyperSphere(points[0], 4);
        AssertNear(points[0], sphere1.ToOpnsHyperSphere().ToIpnsHyperSphere().GetCenter());
        Assert.Equal(2d, sphere1.ToOpnsHyperSphere().ToIpnsHyperSphere().GetRadius(), 13);

        // The line from a point and a direction contains the points p + t d
        var d = points[1] - points[0];
        var line1 = space.CreateOpnsFlat(points[0], points[1]).Blade;
        var line2 = space.CreateOpnsFlat(points[0], (XGaFloat64KVector)d).Blade;
        AssertNear(line1, line2);
        Assert.True(line2.Op(space.CreateIpnsPoint(points[0] + 3 * d).Vector).EMagnitude() < 1e-13);

        AssertNear(Ga.VectorZero, space.CreateIpnsPoint(Ga.VectorZero).GetPosition());
        Assert.Throws<InvalidOperationException>(() => space.CreateIpnsPoint(Ga.VectorTerm(3)));
    }

    [Fact]
    public void ProjectiveMeetAndDecoding()
    {
        var cga = XGaFloat64Processor.Conformal;
        var p = LinFloat64Vector3D.Create(1, -2, 0.5);

        Assert.True(cga.IsValidIpnsPoint(cga.EncodeIpnsPoint(p)));
        Assert.False(cga.IsValidIpnsPoint(cga.EncodeIpnsPoint(p) + cga.VectorTerm(2)));
        Assert.Equal(-2d, cga.DecodeIpnsPointAsVector3D(3 * cga.EncodeIpnsPoint(p)).Y, 14);
        Assert.Equal(-2d, cga.DecodePGaPointAsVector3D(cga.EncodePGaPoint(p)).Y, 14);
    }
}
