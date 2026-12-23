using System.Numerics;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.Tests.GeometricAlgebra;

/// <summary>
/// A minimal, independent dense implementation of a Clifford algebra with a diagonal metric, used
/// to check the library. Multivectors are arrays indexed by the bit pattern of the basis blade.
/// </summary>
internal sealed class ReferenceAlgebra
{
    public int Dimensions { get; }

    public double[] Signature { get; }

    public int Size => 1 << Dimensions;

    /// <summary>The first basis vectors square to -1, the next ones to 0, and all others to +1.</summary>
    public ReferenceAlgebra(int dimensions, int negativeCount, int zeroCount)
    {
        Dimensions = dimensions;
        Signature = Enumerable
            .Range(0, dimensions)
            .Select(i => i < negativeCount ? -1d : i < negativeCount + zeroCount ? 0d : 1d)
            .ToArray();
    }

    /// <summary>The scalar of e_a e_b on e_(a xor b), found by counting transpositions.</summary>
    public double BasisProductSign(int a, int b)
    {
        var sign = 1d;

        for (var i = 0; i < Dimensions; i++)
        {
            if ((b >> i & 1) == 0) continue;

            if ((BitOperations.PopCount((uint)(a >> (i + 1))) & 1) != 0) sign = -sign;
            if ((a >> i & 1) != 0) sign *= Signature[i];
        }

        return sign;
    }

    /// <summary>A product defined by selecting terms of the geometric product by grades (a, b, result).</summary>
    public double[] Product(double[] x, double[] y, Func<int, int, int, bool> gradeFilter)
    {
        var z = new double[Size];

        for (var a = 0; a < Size; a++)
        {
            if (x[a] == 0d) continue;

            for (var b = 0; b < Size; b++)
            {
                if (y[b] == 0d) continue;

                var ga = BitOperations.PopCount((uint)a);
                var gb = BitOperations.PopCount((uint)b);
                var gc = BitOperations.PopCount((uint)(a ^ b));

                if (gradeFilter(ga, gb, gc))
                    z[a ^ b] += BasisProductSign(a, b) * x[a] * y[b];
            }
        }

        return z;
    }

    public double[] Gp(double[] x, double[] y) => Product(x, y, (_, _, _) => true);

    public double[] Op(double[] x, double[] y) => Product(x, y, (a, b, c) => c == a + b);

    public double[] ToArray(XGaFloat64Multivector mv)
    {
        var x = new double[Size];

        foreach (var (id, scalar) in mv.IdScalarPairs)
            x[id.ToInt32()] = scalar;

        return x;
    }

    public XGaFloat64Multivector ToMultivector(XGaFloat64Processor processor, double[] x)
    {
        var composer = processor.CreateMultivectorComposer();

        for (var i = 0; i < Size; i++)
            composer.SetTerm((IndexSet)i, x[i]);

        return composer.GetMultivector();
    }

    public double[] Random(Random rng, double density = 1d)
        => Enumerable
            .Range(0, Size)
            .Select(_ => rng.NextDouble() < density ? 2 * rng.NextDouble() - 1 : 0d)
            .ToArray();

    public static double Distance(double[] x, double[] y)
        => x.Zip(y, (a, b) => Math.Abs(a - b)).Max();
}
