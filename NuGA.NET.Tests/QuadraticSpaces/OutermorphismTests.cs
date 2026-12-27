using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Spaces;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.QuadraticSpaces.Validations.Outermorphisms;
using NuGA.NET.SymmetryOperators.Transforms;
using Xunit;

namespace NuGA.NET.Tests.QuadraticSpaceClasses;

/// <summary>
/// Outermorphisms against algebraic identities and against the older maps of the library. The data of the cameras and filters is
/// simulated.
/// </summary>
public class OutermorphismTests
{
    private readonly Random _random = new(7);

    private Matrix<double> Draw(int m, int n) => DenseMatrix.Create(m, n, (_, _) => 4 * _random.NextDouble() - 2);

    private Vector<double> Draw(int n) => Draw(n, 1).Column(0);

    private Matrix<double> DrawRotation(int n)
    {
        var q = Draw(n, n).QR().Q;

        return q.Determinant() > 0 ? q : -q;
    }

    private static void Near(Matrix<double> a, Matrix<double> b, double tolerance = 1e-10)
        => Assert.True((a - b).FrobeniusNorm() <= tolerance * Math.Max(a.FrobeniusNorm(), b.FrobeniusNorm()), $"{a}{b}");

    private static void Near(Vector<double> a, Vector<double> b, double tolerance = 1e-10) => Near(a.ToColumnMatrix(), b.ToColumnMatrix(), tolerance);

    private static void Near(double a, double b, double tolerance = 1e-10)
        => Assert.True(Math.Abs(a - b) <= tolerance * Math.Max(Math.Abs(a), Math.Abs(b)), $"{a} {b}");

    private static double Size(XGaFloat64Multivector x) => Math.Sqrt(x.IdScalarPairs.Sum(p => p.Value * p.Value));

    private static void SameBlade(QuadraticSubspaceBase a, QuadraticSubspaceBase b, double tolerance = 1e-10)
    {
        Assert.Equal(a.SubspaceDimensions, b.SubspaceDimensions);
        if (a.SubspaceDimensions == 0)
        {
            Near(a.Weight, b.Weight, tolerance);
            return;
        }

        // The cosine of the angle between the two unit blades has the sign of their relative orientation.
        var cross = a.GetBasisMatrix().TransposeThisAndMultiply(b.GetBasisMatrix());
        Near(a.Weight, b.Weight * cross.Determinant(), tolerance);
        Near(a.GetBasisMatrix() * cross, b.GetBasisMatrix(), tolerance);
    }

    private static SylvesterQuadraticSpace Dense(int n)
    {
        var random = new Random(100 + n);
        var q = DenseMatrix.Create(n, n, (_, _) => random.NextDouble() - 0.5).QR().Q;
        var m = q * DenseMatrix.CreateDiagonal(n, n, i => (0.5 + 1.5 * i / (n - 1)) * (i % 3 == 1 ? -1 : 1)) * q.Transpose();

        return SylvesterQuadraticSpace.Sylvester(0.5 * (m + m.Transpose()));
    }

    private void CheckIdentities<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space, int m)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        var n = space.Dimensions;
        var x = (TSpace)space;
        var y = CanonicalQuadraticSpace.SemiEuclidean(m - 1, 1);
        var a = Draw(m, n);
        var f = Outermorphism.FromMatrix(x, y, a);
        var g = Outermorphism.FromMatrix(y, WittQuadraticSpace.Minkowski(5), Draw(5, m));

        for (var k = 0; k <= Math.Min(m, n); k++)
        {
            var blade = space.Subspace(Draw(n, k), 1.7);
            CanonicalSubspace image = f.MapSubspace(blade);
            SameBlade(image, y.Subspace(a * blade.GetBasisMatrix(), blade.Weight));
            SameBlade(g.Compose(f).MapSubspace(blade), g.MapSubspace(image));
            for (var j = 0; j + k <= Math.Min(m, n); j++)
            {
                var other = space.Subspace(Draw(n, j), -0.6);
                SameBlade(f.MapSubspace(blade.GaOp(other)), image.GaOp(f.MapSubspace(other)));
            }

            // The multivectors and the compound matrix give the same image.
            var multivector = f.MapMultivector(f.InputAlgebra.FromSubspace(blade));
            var difference = multivector - f.OutputAlgebra.FromSubspace(image);
            Assert.True(Size(difference) <= 1e-10 * Size(multivector));
            Near(f.CompoundMatrix(k) * Coordinates(f.InputAlgebra, blade, k), Coordinates(f.OutputAlgebra, image, k));
        }

        var c = Draw(n, n);
        var bivector = space.BivectorFromCoefficientsMatrix(c - c.Transpose());
        CanonicalBivector mapped = f.MapBivector(bivector);
        Near(mapped.CoefficientsMatrix, a * (c - c.Transpose()) * a.Transpose());
        Assert.Equal(mapped.CoefficientsMatrix, -mapped.CoefficientsMatrix.Transpose());

        if (n > m)
        {
            Assert.True(f.MapSubspace(space.Subspace(Draw(n, m + 1))).IsZero());
            Assert.False(f.IsInjective);
        }

        Assert.Equal(Math.Min(m, n), f.Rank);
        Assert.Equal(f.Rank, f.Image().SubspaceDimensions);

        if (space.IsDegenerate)
        {
            Assert.Throws<InvalidOperationException>(() => f.Adjoint());
        }
        else
        {
            var adjoint = f.Adjoint();
            for (var k = 1; k <= Math.Min(m, n); k++)
            {
                var (p, q) = (space.Subspace(Draw(n, k)), y.Subspace(Draw(m, k)));
                var back = MapBack(adjoint, q);
                var size = f.CompoundMatrix(k).FrobeniusNorm() * Math.Abs(p.Weight * q.Weight);
                Assert.True(Math.Abs(f.MapSubspace(p).InnerProduct(q) - InnerProduct(space, p, back)) <= 1e-10 * size);
            }
        }
    }

    private static Matrix<double> MapBack<TIn, TOut>(Outermorphism<TIn, TOut> map, CanonicalSubspace blade)
        where TIn : QuadraticSpaceBase where TOut : QuadraticSpaceBase
    {
        var columns = map.GetMatrix() * blade.GetBasisMatrix();
        columns.SetColumn(0, columns.Column(0) * blade.Weight);

        return columns;
    }

    private static double InnerProduct(QuadraticSpaceBase space, QuadraticSubspaceBase a, Matrix<double> columns)
    {
        var k = columns.ColumnCount;
        var gram = a.GetBasisMatrix().TransposeThisAndMultiply(space.GetMetricMatrix() * columns);

        return a.Weight * gram.Determinant() * (k * (k - 1) / 2 % 2 == 0 ? 1 : -1);
    }

    private static Vector<double> Coordinates(XGaQuadraticSpaceAlgebra algebra, QuadraticSubspaceBase blade, int k)
    {
        var terms = algebra.ToCoordinates(algebra.FromSubspace(blade)).IdScalarPairs
            .ToDictionary(p => p.Key.Aggregate(0, (mask, i) => mask | 1 << i), p => p.Value);

        return DenseVector.OfEnumerable(Enumerable.Range(0, 1 << algebra.Dimensions)
            .Where(mask => System.Numerics.BitOperations.PopCount((uint)mask) == k).Select(mask => terms.GetValueOrDefault(mask)));
    }

    [Theory]
    [InlineData(4, 4)]
    [InlineData(6, 4)]
    [InlineData(4, 6)]
    public void IdentitiesInAllMetrics(int n, int m)
    {
        CheckIdentities(EuclideanQuadraticSpace.Euclidean(n), m);
        CheckIdentities(CanonicalQuadraticSpace.SemiEuclidean(n - 2, 2), m);
        CheckIdentities(CanonicalQuadraticSpace.Galilean(n), m);
        CheckIdentities(WittQuadraticSpace.Minkowski(n), m);
        CheckIdentities(Dense(n), m);
    }

    [Fact]
    public void EveryOutputSpaceHasItsOwnTypes()
    {
        var x = EuclideanQuadraticSpace.Euclidean(3);
        var a = Draw(4, 3);
        var blade = x.Subspace(Draw(3, 2));
        var c = Draw(3, 3);
        var bivector = x.BivectorFromCoefficientsMatrix(c - c.Transpose());

        EuclideanSubspace e = Outermorphism.FromMatrix(x, EuclideanQuadraticSpace.Euclidean(4), a).MapSubspace(blade);
        CanonicalSubspace k = Outermorphism.FromMatrix(x, CanonicalQuadraticSpace.Galilean(4), a).MapSubspace(blade);
        SylvesterSubspace s = Outermorphism.FromMatrix(x, Dense(4), a).MapSubspace(blade);
        WittSubspace w = Outermorphism.FromMatrix(x, WittQuadraticSpace.Minkowski(4), a).MapSubspace(blade);
        SylvesterBivector b = Outermorphism.FromMatrix(x, Dense(4), a).MapBivector(bivector);

        SameBlade(e, k);
        SameBlade(e, s);
        SameBlade(e, w);
        Near(b.CoefficientsMatrix, a * bivector.CoefficientsMatrix * a.Transpose());
    }

    [Fact]
    public void OperatorsAgreeWithTheOlderMaps()
    {
        foreach (var space in new[] { CanonicalQuadraticSpace.Minkowski(4), CanonicalQuadraticSpace.Galilean(4), CanonicalQuadraticSpace.Euclidean(4) })
        {
            var f = Outermorphism.FromMatrix(space, Draw(4, 4));
            var blade = space.Subspace(Draw(4, 2), 1.3);
            SameBlade(f.MapSubspace(blade), blade.MapUsing(f.GetMatrix()));
            var c = Draw(4, 4);
            var bivector = space.BivectorFromCoefficientsMatrix(c - c.Transpose());
            Near(f.MapBivector(bivector).CoefficientsMatrix, bivector.MapUsing(f.GetMatrix()).CoefficientsMatrix);
            SameBlade(f.MapSubspace(space.Pseudoscalar()), space.Pseudoscalar(f.Determinant()));
            SameBlade(f.Inverse().MapSubspace(f.MapSubspace(blade)), blade);
            Near((f.Power(-2) * f.Power(2)).GetMatrix(), DenseMatrix.CreateIdentity(4));
            Near(f.Power(3).GetMatrix(), f.GetMatrix() * f.GetMatrix() * f.GetMatrix());

            var g = f.ToXGaOutermorphism();
            var multivector = f.InputAlgebra.FromSubspace(blade);
            var difference = (XGaFloat64Multivector)g.OmMap(multivector) - f.MapMultivector(multivector);
            Assert.True(Size(difference) <= 1e-10 * Size(multivector) * f.CompoundMatrix(2).FrobeniusNorm());
            Near(Outermorphism.FromXGaOutermorphism(space, g).GetMatrix(), f.GetMatrix());
        }

        var x = EuclideanQuadraticSpace.Euclidean(3);
        var spaces = Outermorphism.FromMatrix(x, DenseMatrix.OfDiagonalArray([2, 2, 3])).GetInvariantEigenspaces();
        Assert.Equal([1, 2], spaces.Values.Select(s => s.SubspaceDimensions).Order());
    }

    [Fact]
    public void ASimilitudeAsAnOutermorphism()
    {
        foreach (var space in new[] { CanonicalQuadraticSpace.Minkowski(5), CanonicalQuadraticSpace.Euclidean(5), CanonicalQuadraticSpace.Galilean(5) })
        {
            var normals = DenseMatrix.OfColumnVectors(Enumerable.Range(0, 3).Select(_ => DrawNormal(space)));
            var s = space.Similitude(normals, 1.3);
            var f = Outermorphism.FromSimilitude(s);
            for (var k = 0; k < 6; k++)
            {
                var blade = space.Subspace(Draw(5, k));
                SameBlade(f.MapSubspace(blade), s.MapSubspace(blade));
            }

            Assert.True(f.IsSimilarity());
            Assert.False(f.IsIsometry());
            Near(f.GetSimilarityFactor()!.Value, 1.3);
            if (!space.IsDegenerate) Near(f.TryToSimilitude()!.GetSimilarityMatrix(), f.GetMatrix(), 1e-8);
            Assert.Null(Outermorphism.FromMatrix(space, Draw(5, 5)).TryToSimilitude());
        }
    }

    private Vector<double> DrawNormal(QuadraticSpaceBase space)
    {
        while (true)
        {
            var v = Draw(space.Dimensions);
            if (Math.Abs(space.NormSquared(v)) > 0.3 * v.DotProduct(v)) return v;
        }
    }

    [Fact]
    public void ReflectionsAndProjections()
    {
        foreach (var space in new[] { CanonicalQuadraticSpace.Minkowski(5), CanonicalQuadraticSpace.Euclidean(5), CanonicalQuadraticSpace.Galilean(5) })
        {
            var n = DrawNormal(space);
            var (f, p) = (Outermorphism.HyperplaneReflection(space, n), Outermorphism.HyperplaneProjection(space, n));
            Near(f.MapVector(n), -n);
            Assert.True(f.IsInvolution() && f.IsIsometry() && f.IsSelfAdjoint() && f.IsInvertible);
            Assert.True(p.MapVector(n).L2Norm() <= 1e-12 * n.L2Norm());
            Assert.True(p.IsProjection() && p.IsSelfAdjoint() && p.Rank == 4);

            var b = space.Subspace(DenseMatrix.OfColumnVectors(n, DrawNormal(space)));
            var (q, r, m) = (Outermorphism.SubspaceProjection(b), Outermorphism.SubspaceRejection(b), Outermorphism.SubspaceReflection(b));
            Near(q.GetMatrix(), b.GetProjectionMatrix());
            Near(q.GetMatrix() + r.GetMatrix(), DenseMatrix.CreateIdentity(5));
            Near(m.GetMatrix(), b.GetReflectionMatrix());
            SameBlade(m.MapSubspace(b), b);
            Assert.True(r.MapSubspace(b).IsZero());
        }

        var x = CanonicalQuadraticSpace.Minkowski(4);
        var isotropic = DenseVector.OfArray([0, 0, 1, 1]);
        Assert.Throws<InvalidOperationException>(() => Outermorphism.HyperplaneReflection(x, isotropic));
        Assert.Throws<InvalidOperationException>(() => Outermorphism.HyperplaneProjection(x, isotropic));
        Assert.Throws<InvalidOperationException>(() => Outermorphism.SubspaceProjection(x.Vector(isotropic)));
        Assert.Throws<InvalidOperationException>(() => Outermorphism.SubspaceReflection(x.Vector(isotropic)));
        Assert.Throws<InvalidOperationException>(() => Outermorphism.SubspaceRejection(x.Vector(isotropic)));
        Assert.Throws<ArgumentException>(() => Outermorphism.HyperplaneReflection(x, new DenseVector(4)));
    }

    [Fact]
    public void TwoSpacesNeedTheSameMetric()
    {
        var (x, y) = (EuclideanQuadraticSpace.Euclidean(4), CanonicalQuadraticSpace.Euclidean(4));
        var n = Draw(4);
        var s = x.Similitude(n.ToColumnMatrix(), 2.0);
        var b = x.Subspace(Draw(4, 2));
        CanonicalSubspace image = Outermorphism.HyperplaneReflection(x, y, n).MapSubspace(b);
        SameBlade(image, Outermorphism.HyperplaneReflection(x, n).MapSubspace(b));
        Assert.Same(y, Outermorphism.FromSimilitude(s, y).OutputSpace);
        Assert.Same(y, Outermorphism.SubspaceProjection(b, y).OutputSpace);
        Assert.Same(y, Outermorphism.SubspaceReflection(b, y).OutputSpace);
        Assert.Same(y, Outermorphism.SubspaceRejection(b, y).OutputSpace);
        Near(Outermorphism.Identity(y, x).Compose(Outermorphism.Identity(x, y)).ToOperator().GetMatrix(), DenseMatrix.CreateIdentity(4));

        foreach (var z in new[] { CanonicalQuadraticSpace.Euclidean(5), CanonicalQuadraticSpace.Minkowski(4) })
        {
            Assert.Throws<ArgumentException>(() => Outermorphism.Identity(x, z));
            Assert.Throws<ArgumentException>(() => Outermorphism.HyperplaneReflection(x, z, n));
            Assert.Throws<ArgumentException>(() => Outermorphism.HyperplaneProjection(x, z, n));
            Assert.Throws<ArgumentException>(() => Outermorphism.FromSimilitude(s, z));
            Assert.Throws<ArgumentException>(() => Outermorphism.SubspaceProjection(b, z));
            Assert.Throws<ArgumentException>(() => Outermorphism.SubspaceReflection(b, z));
            Assert.Throws<ArgumentException>(() => Outermorphism.SubspaceRejection(b, z));
        }
    }

    [Theory]
    [InlineData(3)]
    [InlineData(5)]
    public void ChangeOfCoordinatesAgreesWithTheConverter(int n)
    {
        var (c, w) = (CanonicalQuadraticSpace.Minkowski(n), WittQuadraticSpace.Minkowski(n));
        var f = Outermorphism.ChangeOfCoordinates(c, w);
        var x = Draw(n, 2);
        Near(f.MapColumnVectors(x), w.MapColumnVectorsFromCanonical(x));
        Assert.True(f.IsIsometry() && f.Inverse().IsIsometry());
        var (a, b) = (c.Subspace(Draw(n, 2)), c.Subspace(Draw(n, 2)));
        Near(f.MapSubspace(a).InnerProduct(f.MapSubspace(b)), a.InnerProduct(b), 1e-9);
        Assert.Throws<ArgumentException>(() => Outermorphism.ChangeOfCoordinates(c, EuclideanQuadraticSpace.Euclidean(n)));
    }

    [Fact]
    public void KernelPullBackAndDualBlades()
    {
        var (x, y) = (WittQuadraticSpace.Minkowski(5), CanonicalQuadraticSpace.Minkowski(4));
        var f = Outermorphism.FromMatrix(x, y, Draw(4, 5));
        WittSubspace kernel = f.Kernel();
        Assert.Equal(1, kernel.SubspaceDimensions);
        Assert.True((f.GetMatrix() * kernel.GetBasisMatrix()).FrobeniusNorm() <= 1e-13);
        var b = y.Subspace(Draw(4, 2));
        WittSubspace p = f.PullBack(b);
        Assert.Equal(3, p.SubspaceDimensions);
        var q = b.GetBasisMatrix();
        var mapped = f.GetMatrix() * p.GetBasisMatrix();
        Assert.True((mapped - q * q.TransposeThisAndMultiply(mapped)).FrobeniusNorm() <= 1e-10);

        var g = Outermorphism.FromMatrix(y, Draw(4, 4));
        SameBlade(g.PullBack(b), g.Inverse().MapSubspace(b).WithScaledWeight(g.Determinant()));

        // The dual of the image of a hyperplane.
        var plane = y.Subspace(Draw(4, 3));
        var dual = g.MapDualSubspace(plane.GaDual());
        Near(dual.GetProjectionMatrix(), g.MapSubspace(plane).GaDual().GetProjectionMatrix(), 1e-8);
        var normal = g.MapHyperplaneNormal(plane.GaDual().GetBasisMatrix().Column(0));
        var products = g.MapSubspace(plane).GetBasisMatrix().TransposeThisAndMultiply(y.GetMetricWeightedVector(normal));
        Assert.True(products.L2Norm() <= 1e-9 * normal.L2Norm());

        // An injective map keeps blades that are short, and a singular one does not.
        var e = EuclideanQuadraticSpace.Euclidean(3);
        var blade = e.Subspace(DenseMatrix.CreateIdentity(3).SubMatrix(0, 3, 1, 2));
        Near(Outermorphism.FromMatrix(e, DenseMatrix.OfDiagonalArray([1, 1e-7, 1e-7])).MapSubspace(blade).Weight, 1e-14);
        Assert.False(Outermorphism.Scaling(e, 1e-120).MapSubspace(blade).IsZero());
        Assert.True(Outermorphism.FromMatrix(e, DenseMatrix.OfDiagonalArray([1, 1, 0])).MapSubspace(blade).IsZero());
    }

    [Fact]
    public void MatrixFactories()
    {
        var (x, y) = (EuclideanQuadraticSpace.Euclidean(5), EuclideanQuadraticSpace.Euclidean(3));
        var a = Draw(3, 5);
        Near(Outermorphism.FromImages(x, y, a.EnumerateColumns().ToArray()).GetMatrix(), a);
        var frame = Draw(5, 8);
        Near(Outermorphism.FromFrames(x, y, frame, a * frame).GetMatrix(), a);
        var partial = Draw(5, 2);
        Near(Outermorphism.FromFrames(x, y, partial, a * partial).MapColumnVectors(partial), a * partial);
        var selection = Outermorphism.CoordinateSelection(x, y, 4, 0, 2);
        Near(selection.MapVector(DenseVector.OfArray([1, 2, 3, 4, 5])), DenseVector.OfArray([5, 1, 3]));
        Near(selection.Compose(Outermorphism.CoordinateEmbedding(y, x, 4, 0, 2)).GetMatrix(), DenseMatrix.CreateIdentity(3));
        Assert.Throws<ArgumentException>(() => Outermorphism.FromMatrix(x, y, Draw(4, 5)));
        Assert.Throws<ArgumentException>(() => Outermorphism.FromMatrix(y, DenseMatrix.Create(3, 3, double.NaN)));
        Assert.Throws<InvalidOperationException>(() => selection.Inverse());
        Assert.Throws<ArgumentException>(() => selection.MapSubspace(y.Subspace(Draw(3, 1))));
    }

    [Fact]
    public void RatesPassThroughTheMap()
    {
        var (x, y) = (WittQuadraticSpace.Minkowski(5), CanonicalQuadraticSpace.Minkowski(4));
        var f = Outermorphism.FromMatrix(x, y, Draw(4, 5));
        var vectors = Enumerable.Range(0, 2).Select(_ => x.GetCalculus().Variable(Draw(5)).WithRates(Draw(5), Draw(5))).ToArray();
        var blade = SubspaceTangent<WittSubspace, WittBivector, WittSimilitude>.FromVectors(vectors);
        var direct = SubspaceTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>.FromVectors(vectors.Select(v => f.MapVector(v)).ToArray());
        var mapped = f.MapSubspace(blade);
        SameBlade(mapped.Value, direct.Value);
        for (var k = 1; k <= 2; k++)
        {
            Near(mapped.ToBivector().Derivative(k).CoefficientsMatrix, direct.ToBivector().Derivative(k).CoefficientsMatrix, 1e-9);
            Near(f.MapBivector(blade.ToBivector()).Derivative(k).CoefficientsMatrix, direct.ToBivector().Derivative(k).CoefficientsMatrix, 1e-9);
        }
    }

    // --------------------------------------------------------------------------------------------------- applications

    private static readonly Matrix<double> K = DenseMatrix.OfArray(new[,] { { 800.0, 2, 320 }, { 0, 780, 240 }, { 0, 0, 1 } });

    [Fact]
    public void AffineMapsAndHomographies()
    {
        var p = PGaGeometricSpace.Create(3);
        var (a, t, x, d) = (Draw(3, 3), Draw(3), Draw(3), Draw(3));
        var f = p.AffineMap(a, t);
        Assert.True(f.IsAffine);
        Near(f.MapPoint(x), a * x + t);
        SameBlade(f.MapFlat(p.Point(x, 1.3)), p.Point(a * x + t, 1.3));
        SameBlade(f.MapFlat(p.Line(x, d)), p.Line(a * x + t, a * d));
        SameBlade(f.MapFlat(p.Line(x, d)).HodgeDual(), f.MapDualFlat(p.DualLine(x, d)));
        SameBlade(f.Inverse().MapFlat(f.MapFlat(p.Line(x, d))), p.Line(x, d), 1e-9);

        var motor = p.Translation(t).Compose(p.EuclideanRotation(DrawRotation(3)));
        SameBlade(p.MotorMap(motor).MapFlat(p.Line(x, d)), motor.MapSubspace(p.Line(x, d)));
        SameBlade(p.MotorMap(motor).MapFlat(p.HyperPlane(d, 0.4)), motor.MapSubspace(p.HyperPlane(d, 0.4)));

        var h = DenseMatrix.CreateIdentity(4) + 0.1 * Draw(4, 4);
        var g = p.Homography(h);
        Near(p.DecodePoint(g.MapFlat(p.Point(x))), g.MapPoint(x));
        Near(g.Inverse().Compose(g).MapPoint(x), x);
        Assert.Throws<ArgumentException>(() => p.Homography(DenseMatrix.Create(4, 4, 1.0)));
    }

    [Fact]
    public void TheCamera()
    {
        var p = PGaGeometricSpace.Create(3);
        var camera = p.PinholeCamera(K, DrawRotation(3), DenseVector.OfArray([0.1, -0.2, 6]));
        var image = camera.OutputSpace;
        var (x, d) = (Draw(3), Draw(3));
        var (u, v) = (camera.MapPoint(x), camera.MapPoint(x + d));
        SameBlade(camera.MapFlat(p.Point(x)), image.Point(u, camera.Depth(x)));
        var line = image.DecodeHyperPlane(camera.MapFlat(p.Line(x, d)));
        foreach (var w in new[] { u, v })
            Assert.True(Math.Abs(line.Normal.DotProduct(w) + line.OriginDistance) <= 1e-9 * w.L2Norm());

        var center = camera.GetCenter();
        Near(p.DecodeFlat(camera.PullBackFlat(image.Point(u)), x).Center, x, 1e-9);
        Near(p.DecodeFlat(camera.PullBackFlat(image.Point(u)), center).Center, center, 1e-9);
        var plane = p.DecodeHyperPlane(camera.PullBackFlat(image.Line(u, v - u)));
        foreach (var w in new[] { x, x + d, center })
            Assert.True(Math.Abs(plane.Normal.DotProduct(w) + plane.OriginDistance) <= 1e-9 * Math.Max(1, w.L2Norm()));
        SameBlade(camera.PullBackDualFlat(image.DualLine(u, v - u)), camera.PullBackFlat(image.Line(u, v - u)).HodgeDual());

        Assert.Throws<ArgumentException>(() => p.PinholeCamera(DenseMatrix.CreateIdentity(2)));
        Assert.Throws<ArgumentException>(() => p.PinholeCamera(DenseMatrix.OfDiagonalArray([1, 1, 0])));
        Assert.Throws<InvalidOperationException>(() => p.AffineMap(null).GetCenter());
    }

    [Theory]
    [InlineData(3)]
    [InlineData(6)]
    public void TheReducedClarkeTransform(int n)
    {
        var clarke = new ClarkeTransform(n);
        var f = clarke.GetPlaneOutermorphism();
        var c = f.GetMatrix();
        var (u, i) = (c.TransposeThisAndMultiply(Draw(f.OutputSpace.Dimensions)), c.TransposeThisAndMultiply(Draw(f.OutputSpace.Dimensions)));
        var b = f.InputSpace.Vector(u).GaOp(f.InputSpace.Vector(i));
        SameBlade(f.MapSubspace(b), f.OutputSpace.Vector(c * u).GaOp(f.OutputSpace.Vector(c * i)));
        Near(Math.Abs(f.MapSubspace(b).Weight), Math.Abs(b.Weight));
        Near((c * u).DotProduct(c * i), u.DotProduct(i));
        Near(clarke.GetPlaneOutermorphism(1).GetMatrix(), clarke.Matrix.SubMatrix(1, 2, 0, n));
        Assert.Throws<ArgumentException>(() => clarke.GetPlaneOutermorphism(0));
    }

    [Theory]
    [InlineData(Frame.Body)]
    [InlineData(Frame.World)]
    public void CameraMeasurementsAndTheirRates(Frame frame)
    {
        var p = PGaGeometricSpace.Create(3);
        var s = MotorStates.Create(p);
        var pose = s.Exp(DenseVector.OfArray([0.3, -0.2, 0.25, 0.4, -0.1, 0.2]));
        var (r, t, _) = s.Decode(pose);
        Vector<double> Seen(Vector<double> v) => frame == Frame.Body ? r.TransposeThisAndMultiply(v - t) : r * v + t;

        var camera = p.PinholeCamera(K, DrawRotation(3), DenseVector.OfArray([0, 0, 8.0]));
        var x = Enumerable.Range(0, 12).Select(_ => 0.7 * Draw(3)).ToArray();
        var d = x.Select(_ => Draw(3)).ToArray();
        var starts = x.Select(v => camera.MapPoint(Seen(v))).ToArray();
        var ends = x.Zip(d, (v, w) => camera.MapPoint(Seen(v + 0.5 * w / w.L2Norm()))).ToArray();

        var f = MotorFilter.Create(s.CreateGaussian(s.Exp(new DenseVector(6)), Covariance.FromVariance(6, 0.5)));
        var noise = Covariance.FromVariance(2, 0.01);
        var points = f.Measurements.CameraPoints(camera, x, starts, noise, frame);
        var lines = f.Measurements.CameraLines(camera, x, d, starts, ends, noise, frame);
        foreach (var m in new[] { points, lines })
        {
            var (residual, _) = m.Linearize(s, pose);
            Assert.True(residual.AbsoluteMaximum() <= 1e-8);
            var other = s.Move(pose, DenseVector.OfArray([0.02, 0.01, -0.03, 0.01, 0.02, 0.01]));
            var (_, rates) = m.Linearize(s, other);
            const double h = 1e-6;
            for (var k = 0; k < 6; k++)
            {
                var step = DenseVector.Create(6, i => i == k ? h : 0);
                var numeric = (m.Linearize(s, s.Move(other, -step)).Residual - m.Linearize(s, s.Move(other, step)).Residual) / (2 * h);
                Near(rates.Column(k), numeric, 1e-6);
            }
        }

        f.Update(points);
        f.Update(lines);
        Assert.True(s.Difference(pose, f.Mean).AbsoluteMaximum() <= 1e-3);
        Assert.Throws<ArgumentException>(() => f.Measurements.CameraPoints(p.AffineMap(DenseMatrix.CreateIdentity(3)).Inverse(), x, starts, noise));
    }
}

/// <summary>Short runs of the accuracy evaluator of the outermorphisms.</summary>
public class OutermorphismValidationTests
{
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void ResultsMatchThe128BitReferences(int n)
        => Assert.All(OutermorphismAccuracyEvaluator.MeasureAll(n, n, 24), x => Assert.False(x.IsDefect, x.ToString()));
}
