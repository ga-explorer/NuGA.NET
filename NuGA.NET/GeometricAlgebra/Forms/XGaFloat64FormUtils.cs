using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Forms;

/// <summary>Operations on the components of forms, which may carry derivatives.</summary>
internal static class XGaFloat64FormUtils
{
    /// <summary>The truncation of a jet without derivatives.</summary>
    private static readonly JetTruncation None = JetTruncation.Taylor(0);

    public static XGaFloat64MultivectorJet Constant(XGaFloat64Multivector x) => XGaFloat64MultivectorJet.Constant(None, x);

    /// <summary>eᵢ ∧ eⱼ ∧ … for indices in any order.</summary>
    public static XGaFloat64KVector Blade(XGaFloat64Processor processor, IReadOnlyList<int> indices)
    {
        if (indices.Distinct().Count() != indices.Count || indices.Any(i => i < 0))
            throw new ArgumentException("Expected different basis vectors.", nameof(indices));

        return indices.Aggregate((XGaFloat64KVector)processor.ScalarOne, (b, i) => b.Op((XGaFloat64KVector)processor.VectorTerm(i)));
    }

    public static XGaFloat64KVector Volume(XGaFloat64Processor processor, int n) => Blade(processor, Enumerable.Range(0, n).ToArray());

    /// <summary>The product of the squares of the basis vectors of a blade.</summary>
    private static double Square(XGaFloat64Processor processor, IndexSet blade) => blade.Aggregate(1d, (s, i) =>
    {
        var e = processor.VectorTerm(i);

        return s * e.Sp((XGaFloat64Multivector)e);
    });

    /// <summary>The components of the form of a multivector. The metric is diagonal with the numbers 1, −1 and 0.</summary>
    public static XGaFloat64Multivector Lower(XGaFloat64Multivector x)
        => x.IdScalarPairs.Aggregate((XGaFloat64Multivector)x.Processor.ScalarZero,
            (sum, t) => sum.Add(x.Processor.KVectorTerm(t.Key, t.Value * Square(x.Processor, t.Key))));

    /// <summary>The multivector of a form.</summary>
    public static XGaFloat64Multivector Raise(XGaFloat64Multivector components, int n)
    {
        RequireMetric(components.Processor, n);

        return Lower(components);
    }

    public static void RequireMetric(XGaFloat64Processor processor, int n)
    {
        for (var i = 0; i < n; i++)
            if (Square(processor, IndexSet.Create([i], true)) == 0)
                throw new InvalidOperationException("This needs a metric that is not degenerate.");
    }

    public static XGaFloat64Multivector Hodge(XGaFloat64Multivector components, int n)
        => Raise(components, n).Reverse().ELcp(Volume(components.Processor, n));

    /// <summary>
    /// The outermorphism with the given images of the basis vectors in another algebra. The images and x may have derivatives.
    /// </summary>
    public static XGaFloat64MultivectorJet Map(
        IReadOnlyList<XGaFloat64MultivectorJet> images, XGaFloat64MultivectorJet x, XGaFloat64Processor target)
    {
        var sum = XGaFloat64MultivectorJet.Constant(x.Truncation, target.ScalarZero);
        var one = XGaFloat64MultivectorJet.Constant(x.Truncation, target.ScalarOne);
        foreach (var blade in x.Coefficients.SelectMany(c => c.Ids).Distinct())
        {
            var indices = blade.ToArray();
            sum += indices.Aggregate(one, (b, i) => b.Op(images[i])) * x[indices];
        }

        return sum;
    }
}
