using System.Numerics;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.IndexSets;
using Xunit;

namespace NuGA.NET.Tests.GeometricAlgebra;

/// <summary>Compares every product with an independent dense implementation, for several metrics.</summary>
public class ProductTests
{
    public static TheoryData<int, int, int> Metrics => new()
    {
        { 5, 0, 0 }, { 5, 1, 0 }, { 4, 0, 1 }, { 5, 2, 1 }
    };

    private static readonly (string Name, Func<int, int, int, bool> Filter)[] GradeFilters =
    [
        ("Gp", (_, _, _) => true),
        ("Op", (a, b, c) => c == a + b),
        ("Lcp", (a, b, c) => c == b - a),
        ("Rcp", (a, b, c) => c == a - b),
        ("Sp", (_, _, c) => c == 0),
        ("Fdp", (a, b, c) => c == Math.Abs(a - b)),
        ("Hip", (a, b, c) => a > 0 && b > 0 && c == Math.Abs(a - b))
    ];

    private static XGaFloat64Multivector Apply(string name, XGaFloat64Multivector a, XGaFloat64Multivector b, bool euclidean)
        => (name, euclidean) switch
        {
            ("Gp", false) => a.Gp(b), ("Gp", true) => a.EGp(b),
            ("Op", _) => a.Op(b),
            ("Lcp", false) => a.Lcp(b), ("Lcp", true) => a.ELcp(b),
            ("Rcp", false) => a.Rcp(b), ("Rcp", true) => a.ERcp(b),
            ("Sp", false) => a.Processor.Scalar(a.Sp(b)), ("Sp", true) => a.Processor.Scalar(a.ESp(b)),
            ("Fdp", false) => a.Fdp(b), ("Fdp", true) => a.EFdp(b),
            ("Hip", false) => a.Hip(b), ("Hip", true) => a.EHip(b),
            ("Cp", false) => a.Cp(b), ("Cp", true) => a.ECp(b),
            ("Acp", false) => a.Acp(b), ("Acp", true) => a.EAcp(b),
            _ => throw new ArgumentException(name)
        };

    /// <summary>All the storage types a multivector can have.</summary>
    private static IEnumerable<XGaFloat64Multivector> Operands(ReferenceAlgebra algebra, XGaFloat64Processor processor, Random rng)
    {
        yield return algebra.ToMultivector(processor, algebra.Random(rng));
        yield return algebra.ToMultivector(processor, algebra.Random(rng, 0.3));
        yield return algebra.ToMultivector(processor, algebra.Random(rng, 0.5)).ToUniformMultivector();
        yield return processor.Scalar(1.5);
        yield return processor.Scalar(1.5).ToUniformMultivector();

        for (var grade = 1; grade <= algebra.Dimensions; grade++)
        {
            var x = algebra.Random(rng);

            for (var i = 0; i < x.Length; i++)
                if (BitOperations.PopCount((uint)i) != grade)
                    x[i] = 0;

            yield return algebra.ToMultivector(processor, x).GetKVectorPart(grade);
        }
    }

    [Theory]
    [MemberData(nameof(Metrics))]
    public void ProductsMatchReference(int n, int q, int r)
    {
        var rng = new Random(1);
        var processor = XGaFloat64Processor.Create(q, r);

        foreach (var euclidean in new[] { false, true })
        {
            var algebra = euclidean ? new ReferenceAlgebra(n, 0, 0) : new ReferenceAlgebra(n, q, r);

            var left = Operands(algebra, processor, rng).ToArray();
            var right = Operands(algebra, processor, rng).ToArray();

            foreach (var a in left)
            foreach (var b in right)
            {
                var x = algebra.ToArray(a);
                var y = algebra.ToArray(b);

                foreach (var (name, filter) in GradeFilters)
                {
                    var actual = algebra.ToArray(Apply(name, a, b, euclidean));
                    var expected = algebra.Product(x, y, filter);

                    Assert.True(
                        ReferenceAlgebra.Distance(actual, expected) < 1e-13,
                        $"{name} euclidean={euclidean} {a.GetType().Name} {b.GetType().Name}"
                    );
                }

                var xy = algebra.Gp(x, y);
                var yx = algebra.Gp(y, x);

                Assert.True(ReferenceAlgebra.Distance(algebra.ToArray(Apply("Cp", a, b, euclidean)), xy.Zip(yx, (s, t) => 0.5 * (s - t)).ToArray()) < 1e-13);
                Assert.True(ReferenceAlgebra.Distance(algebra.ToArray(Apply("Acp", a, b, euclidean)), xy.Zip(yx, (s, t) => 0.5 * (s + t)).ToArray()) < 1e-13);
            }
        }
    }

    [Theory]
    [MemberData(nameof(Metrics))]
    public void SumsAndInvolutionsMatchReference(int n, int q, int r)
    {
        var rng = new Random(2);
        var processor = XGaFloat64Processor.Create(q, r);
        var algebra = new ReferenceAlgebra(n, q, r);

        var left = Operands(algebra, processor, rng).Append(processor.ScalarZero).ToArray();
        var right = Operands(algebra, processor, rng).Append(processor.ScalarZero).ToArray();

        double[] Signed(double[] x, Func<int, int> exponent)
            => x.Select((s, i) => exponent(BitOperations.PopCount((uint)i)) % 2 == 0 ? s : -s).ToArray();

        foreach (var a in left)
        {
            var x = algebra.ToArray(a);

            Assert.Equal(Signed(x, k => k * (k - 1) / 2), algebra.ToArray(a.Reverse()));
            Assert.Equal(Signed(x, k => k), algebra.ToArray(a.GradeInvolution()));
            Assert.Equal(Signed(x, k => k * (k + 1) / 2), algebra.ToArray(a.CliffordConjugate()));
            Assert.Equal(Math.Sqrt(x.Sum(s => s * s)), a.EMagnitude(), 14);

            foreach (var b in right)
            {
                var y = algebra.ToArray(b);

                Assert.True(ReferenceAlgebra.Distance(algebra.ToArray(a + b), x.Zip(y, (s, t) => s + t).ToArray()) < 1e-15);
                Assert.True(ReferenceAlgebra.Distance(algebra.ToArray(a - b), x.Zip(y, (s, t) => s - t).ToArray()) < 1e-15);
            }
        }
    }

    [Fact]
    public void SignedBasisBladeProductsKeepTheSignOfBothOperands()
    {
        const int n = 4;
        var metric = XGaFloat64Processor.Create(1, 1);
        var algebra = new ReferenceAlgebra(n, 1, 1);
        var euclidean = new ReferenceAlgebra(n, 0, 0);

        for (var i = 0; i < algebra.Size; i++)
        for (var j = 0; j < algebra.Size; j++)
        {
            var a = metric.BasisBlade((IndexSet)i).Negative();
            var b = metric.BasisBlade((IndexSet)j).Negative();

            // The two negative signs cancel in every bilinear product
            Assert.Equal(algebra.BasisProductSign(i, j), (double)a.Gp(b).Sign.Value);
            Assert.Equal(euclidean.BasisProductSign(i, j), (double)a.EGp(b).Sign.Value);

            if (i == j)
            {
                Assert.Equal(algebra.BasisProductSign(i, j), (double)a.Sp(b).Sign.Value);
                Assert.Equal(euclidean.BasisProductSign(i, j), (double)a.ESp(b).Sign.Value);
            }
        }
    }

    [Fact]
    public void KVectorComposerAddsScalarsOnce()
    {
        var processor = XGaFloat64Processor.Euclidean;

        var composer = processor.CreateKVectorComposer(0);
        composer.AddTerm(IndexSet.EmptySet, 2d);
        composer.AddKVector(processor.Scalar(3d));
        composer.SubtractKVectorScaled(processor.Scalar(1d), 0.5);

        Assert.Equal(4.5, composer.GetKVector().Scalar());
    }

    [Fact]
    public void GradedComposerReturnsHigherGradeParts()
    {
        var processor = XGaFloat64Processor.Euclidean;
        var composer = processor.CreateMultivectorComposer();
        composer.SetTerm((IndexSet)7, 2d);

        var part = composer.GetKVectorPart(3);
        composer.AddTerm((IndexSet)7, 1d);

        Assert.Equal(2d, part[(IndexSet)7]);
        Assert.Equal(3d, composer.GetKVectorPart(3)[(IndexSet)7]);

        composer.RemoveTerm((IndexSet)7);
        Assert.True(composer.IsZero);
    }

    [Theory]
    [InlineData(1e-200)]
    [InlineData(1e200)]
    public void MagnitudesDoNotOverflowOrUnderflow(double scale)
    {
        var v = XGaFloat64Processor.Conformal.Vector(1 * scale, 3 * scale, 4 * scale);

        Assert.Equal(1d, v.EMagnitude() / (Math.Sqrt(26) * scale), 14);
        Assert.Equal(1d, v.Magnitude() / (Math.Sqrt(24) * scale), 14);
    }
}
