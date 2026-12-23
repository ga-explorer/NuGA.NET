using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.GeometricAlgebra.Spaces;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.Structures.IndexSets;
using Xunit;

namespace NuGA.NET.Tests.GeometricAlgebra;

/// <summary>Checks multivectors in any metric and their conversions to and from the quadratic-space objects.</summary>
public class QuadraticSpaceAlgebraTests
{
    private const int N = 5;

    private static Matrix<double> RandomMatrix(Random random, int rows, int columns)
        => DenseMatrix.Create(rows, columns, (_, _) => 2 * random.NextDouble() - 1);

    private static SylvesterQuadraticSpace DenseSpace(int seed)
    {
        var a = RandomMatrix(new Random(seed), N, N);

        return SylvesterQuadraticSpace.Sylvester(a + a.Transpose());
    }

    public static TheoryData<int> Spaces => [0, 1, 2, 3, 4, 5];

    private static QuadraticSpaceBase Space(int index) => index switch
    {
        0 => EuclideanQuadraticSpace.Euclidean(N),
        1 => CanonicalQuadraticSpace.FromSignature(2, 2, 1),
        2 => WittQuadraticSpace.Witt(3, 2),
        3 => DenseSpace(1),
        4 => DenseSpace(2),
        _ => SylvesterQuadraticSpace.Sylvester(CanonicalQuadraticSpace.FromSignature(3, 1, 1), RandomMatrix(new Random(3), N, N).QR().Q)
    };

    private static XGaFloat64Multivector Random(Random random, XGaFloat64Processor processor)
    {
        var composer = processor.CreateMultivectorComposer();
        for (var id = 0; id < 1 << N; id++) composer.SetTerm((IndexSet)id, 2 * random.NextDouble() - 1);

        return composer.GetMultivector();
    }

    private static void AssertNear(XGaFloat64Multivector expected, XGaFloat64Multivector actual, double tolerance = 1e-12)
        => Assert.True((expected - actual).EMagnitude() <= tolerance * Math.Max(1, expected.EMagnitude()), $"error {(expected - actual).EMagnitude():E2}");

    [Theory, MemberData(nameof(Spaces))]
    public void VectorsObeyTheMetric(int index)
    {
        var space = Space(index);
        var algebra = space.CreateGeometricAlgebra();
        var e = Enumerable.Range(0, N).Select(i => (XGaFloat64Multivector)XGaFloat64Processor.Euclidean.VectorTerm(i)).ToArray();

        for (var i = 0; i < N; i++)
            for (var j = 0; j < N; j++)
            {
                // e_i e_j = M_ij + e_i ∧ e_j
                var product = algebra.Gp(e[i], e[j]);
                AssertNear((XGaFloat64Multivector)XGaFloat64Processor.Euclidean.Scalar(space.MetricMatrixItem(i, j)) + e[i].Op(e[j]), product);
                Assert.Equal(space.MetricMatrixItem(i, j), algebra.Sp(e[i], e[j]), 12);
            }
    }

    [Theory, MemberData(nameof(Spaces))]
    public void ProductsInCoordinates(int index)
    {
        var random = new Random(index);
        var algebra = Space(index).CreateGeometricAlgebra();
        var ga = XGaFloat64Processor.Euclidean;
        var (a, b, c) = (Random(random, ga), Random(random, ga), Random(random, ga));

        AssertNear(a, algebra.ToCoordinates(algebra.FromCoordinates(a)));
        AssertNear(algebra.Gp(algebra.Gp(a, b), c), algebra.Gp(a, algebra.Gp(b, c)), 1e-11);

        // The outer product does not depend on the metric, and v·B = v ⌋ B + v ∧ B for a vector v.
        AssertNear(a.Op(b), algebra.ToCoordinates(algebra.FromCoordinates(a).Op(algebra.FromCoordinates(b))));
        var v = a.GetVectorPart();
        AssertNear(algebra.Gp(v, b), algebra.Lcp(v, b) + v.Op(b));
    }

    [Theory, MemberData(nameof(Spaces))]
    public void VectorConversion(int index)
    {
        var space = Space(index);
        var algebra = space.CreateGeometricAlgebra();
        var v = RandomMatrix(new Random(index), N, 1).Column(0);

        Assert.True((algebra.ToVector(algebra.FromVector(v)) - v).L2Norm() < 1e-13);
        Assert.Throws<ArgumentException>(() => algebra.FromVector(DenseVector.Create(N + 1, 1)));
        Assert.Throws<ArgumentException>(() => algebra.ToCoordinates(XGaFloat64Processor.Create(4, 1).VectorTerm(0)));
    }

    // The conversions of typed objects, for one family of spaces.
    private static void CheckConversions<TSpace, TSubspace, TBivector, TSimilitude>(QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : NuGA.NET.QuadraticSpaces.Subspaces.QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : NuGA.NET.QuadraticSpaces.Bivectors.QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : NuGA.NET.QuadraticSpaces.Similitudes.QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        var random = new Random(8);
        var algebra = space.CreateGeometricAlgebra();

        for (var k = 0; k <= N; k++)
        {
            var subspace = k == 0 ? space.Scalar(-1.5) : space.Subspace(RandomMatrix(random, N, k), 1.5);
            var blade = algebra.FromSubspace(subspace);
            var back = space.SubspaceFromBlade(algebra, blade);
            Assert.Equal(k, back.SubspaceDimensions);
            AssertNear(blade, algebra.FromSubspace(back));

            if (k == 0) continue;

            // The contraction with a vector agrees in both representations.
            var v = RandomMatrix(random, N, 1).Column(0);
            AssertNear(algebra.FromVector(v).Lcp(blade), algebra.FromSubspace(subspace.VectorLeftContraction(v)), 1e-11);
        }

        var c = RandomMatrix(random, N, N);
        var bivector = space.BivectorFromCoefficientsMatrix((c - c.Transpose()) * 0.3);
        var mv = algebra.FromBivector(bivector);
        Assert.True((space.BivectorFromMultivector(algebra, mv).CoefficientsMatrix - bivector.CoefficientsMatrix).FrobeniusNorm() < 1e-12);

        var similitude = bivector.Exp();
        var versor = algebra.FromSimilitude(similitude);
        Assert.True((algebra.VersorToMatrix(versor) - similitude.GetSimilarityMatrix()).FrobeniusNorm() < 1e-10);
        Assert.True((space.SimilitudeFromVersor(algebra, versor, 2).GetSimilarityMatrix() - 2 * similitude.GetSimilarityMatrix()).FrobeniusNorm() < 1e-9);
    }

    [Fact]
    public void ConversionsInEveryFamily()
    {
        CheckConversions(EuclideanQuadraticSpace.Euclidean(N));
        CheckConversions(CanonicalQuadraticSpace.FromSignature(3, 2, 0));
        CheckConversions(WittQuadraticSpace.Witt(3, 2));
        CheckConversions(DenseSpace(1));
    }

    [Fact]
    public void OtherKVectorsAreNotSubspaces()
    {
        var space = CanonicalQuadraticSpace.Minkowski(N);
        var algebra = space.CreateGeometricAlgebra();
        var sum = algebra.Processor.VectorTerm(0).Op(algebra.Processor.VectorTerm(1)) + algebra.Processor.VectorTerm(2).Op(algebra.Processor.VectorTerm(3));

        Assert.Throws<ArgumentException>(() => space.SubspaceFromBlade(algebra, sum.GetKVectorPart(2)));
        Assert.Throws<ArgumentException>(() => CanonicalQuadraticSpace.Lorentzian(N).SubspaceFromBlade(algebra, sum.GetKVectorPart(2)));
    }
}
