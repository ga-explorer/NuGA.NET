using System.Numerics;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.QuadraticSpaces.Validations;
using NuGA.NET.Structures.IndexSets;
using Float128 = NuGA.NET.Scalars.Float128;
using Float128Matrix = NuGA.NET.Scalars.Float128Matrix;

namespace NuGA.NET.GeometricAlgebra.Validations;

/// <summary>
/// The oracle of the geometric algebra validations: a dense Clifford algebra over a diagonal metric in 128-bit
/// (double-double) arithmetic, with about 32 significant digits. A multivector is an array of 2ⁿ scalars, where the
/// bits of the array index name the basis vectors of the blade. Every product comes from one sign rule that counts
/// transpositions, so the oracle shares no code with the library's products.
/// </summary>
public sealed class Float128Algebra
{
    private readonly double[] _signature;

    /// <summary>Creates the algebra of a diagonal metric.</summary>
    /// <param name="signature">The square (−1, 0 or +1) of each basis vector.</param>
    public Float128Algebra(double[] signature)
    {
        _signature = signature;
        Dimensions = signature.Length;
        Metric = Float128Matrix.Identity(Dimensions);
        for (var i = 0; i < Dimensions; i++)
            Metric[i, i] = signature[i];
    }

    /// <summary>The number of basis vectors.</summary>
    public int Dimensions { get; }

    /// <summary>The number of basis blades, 2ⁿ.</summary>
    public int Size => 1 << Dimensions;

    /// <summary>The metric matrix.</summary>
    public Float128Matrix Metric { get; }

    /// <summary>True if no basis vector is null, so the pseudoscalar has an inverse.</summary>
    public bool IsNonDegenerate => _signature.All(s => s != 0d);

    /// <summary>The grade of the basis blade with the given bit pattern.</summary>
    public static int Grade(int blade) => BitOperations.PopCount((uint)blade);

    private double ProductSign(int a, int b)
    {
        var sign = 1d;
        for (var i = 0; i < Dimensions; i++)
        {
            if ((b >> i & 1) == 0) continue;
            if ((Grade(a >> (i + 1)) & 1) != 0) sign = -sign;
            if ((a >> i & 1) != 0) sign *= _signature[i];
        }

        return sign;
    }

    // -----------------------------------------------------------------------------------------------------------------
    // Construction
    // -----------------------------------------------------------------------------------------------------------------

    /// <summary>The zero multivector.</summary>
    public Float128[] Zero() => new Float128[Size];

    /// <summary>The multivector of one scalar.</summary>
    public Float128[] Scalar(Float128 value)
    {
        var result = Zero();
        result[0] = value;
        return result;
    }

    /// <summary>The vector stored in one column of a matrix.</summary>
    public Float128[] Vector(Float128Matrix columns, int column = 0)
    {
        var result = Zero();
        for (var i = 0; i < Dimensions; i++)
            result[1 << i] = columns[i, column];

        return result;
    }

    /// <summary>The bivector Σ C(i,j) eᵢ∧eⱼ over i &lt; j of a skew-symmetric coefficient matrix.</summary>
    public Float128[] Bivector(Float128Matrix coefficients)
    {
        var result = Zero();
        for (var i = 0; i < Dimensions; i++)
            for (var j = i + 1; j < Dimensions; j++)
                result[1 << i | 1 << j] = coefficients[i, j];

        return result;
    }

    /// <summary>The blade w·a₁∧a₂∧⋯ of the columns of a matrix.</summary>
    public Float128[] Blade(Float128Matrix columns, Float128 weight)
    {
        var result = Scalar(weight);
        for (var j = 0; j < columns.Columns; j++)
            result = Op(result, Vector(columns, j));

        return result;
    }

    /// <summary>The pseudoscalar e₁∧e₂∧⋯.</summary>
    public Float128[] Pseudoscalar()
    {
        var result = Zero();
        result[Size - 1] = Float128.One;
        return result;
    }

    // -----------------------------------------------------------------------------------------------------------------
    // Products and involutions
    // -----------------------------------------------------------------------------------------------------------------

    /// <summary>The part of the geometric product selected by the grades of the two operands and the result.</summary>
    public Float128[] Product(Float128[] x, Float128[] y, Func<int, int, int, bool> grades)
    {
        var result = Zero();
        var support = Enumerable.Range(0, Size).Where(b => y[b] != Float128.Zero).ToArray();

        for (var a = 0; a < Size; a++)
        {
            if (x[a] == Float128.Zero) continue;

            foreach (var b in support)
            {
                if (!grades(Grade(a), Grade(b), Grade(a ^ b))) continue;

                var sign = ProductSign(a, b);
                if (sign > 0d) result[a ^ b] += x[a] * y[b];
                else if (sign < 0d) result[a ^ b] -= x[a] * y[b];
            }
        }

        return result;
    }

    /// <summary>The geometric product.</summary>
    public Float128[] Gp(Float128[] x, Float128[] y) => Product(x, y, (_, _, _) => true);

    /// <summary>The outer product.</summary>
    public Float128[] Op(Float128[] x, Float128[] y) => Product(x, y, (a, b, c) => c == a + b);

    /// <summary>The left contraction x⌋y.</summary>
    public Float128[] Lcp(Float128[] x, Float128[] y) => Product(x, y, (a, b, c) => c == b - a);

    /// <summary>The right contraction x⌊y.</summary>
    public Float128[] Rcp(Float128[] x, Float128[] y) => Product(x, y, (a, b, c) => c == a - b);

    /// <summary>The scalar part of the geometric product.</summary>
    public Float128 Sp(Float128[] x, Float128[] y) => Product(x, y, (_, _, c) => c == 0)[0];

    /// <summary>The sum s·x + t·y.</summary>
    public static Float128[] Combine(Float128 s, Float128[] x, Float128 t, Float128[] y)
        => x.Zip(y, (a, b) => s * a + t * b).ToArray();

    /// <summary>The multivector scaled by a number.</summary>
    public static Float128[] Scale(Float128 s, Float128[] x)
        => x.Select(a => s * a).ToArray();

    /// <summary>The multivector with a sign chosen by the grade of each term.</summary>
    public static Float128[] MapGrades(Float128[] x, Func<int, int> sign)
        => x.Select((a, i) => sign(Grade(i)) switch { 0 => Float128.Zero, < 0 => -a, _ => a }).ToArray();

    /// <summary>The reverse.</summary>
    public static Float128[] Reverse(Float128[] x) => MapGrades(x, k => (k & 2) == 0 ? 1 : -1);

    /// <summary>The grade involution.</summary>
    public static Float128[] GradeInvolution(Float128[] x) => MapGrades(x, k => (k & 1) == 0 ? 1 : -1);

    /// <summary>The Clifford conjugate.</summary>
    public static Float128[] CliffordConjugate(Float128[] x) => MapGrades(x, k => ((k + 1) & 2) == 0 ? 1 : -1);

    /// <summary>The part of one grade.</summary>
    public static Float128[] GradePart(Float128[] x, int grade) => MapGrades(x, k => k == grade ? 1 : 0);

    /// <summary>The commutator (xy − yx)/2.</summary>
    public Float128[] Commutator(Float128[] x, Float128[] y)
        => Combine(0.5, Gp(x, y), -0.5, Gp(y, x));

    /// <summary>The inverse of a versor or a non-null blade, x̃/(x x̃).</summary>
    public Float128[] VersorInverse(Float128[] x)
        => Scale(Float128.One / Sp(x, Reverse(x)), Reverse(x));

    /// <summary>The versor action x ↦ V x V⁻¹, with the grade involution of x if V is odd.</summary>
    public Float128[] Conjugate(Float128[] versor, bool isOdd, Float128[] x)
        => Gp(Gp(versor, isOdd ? GradeInvolution(x) : x), VersorInverse(versor));

    /// <summary>The exponential of a multivector, by scaling, a Taylor series and repeated squaring.</summary>
    public Float128[] Exp(Float128[] x)
    {
        var norm = Math.Sqrt(x.Sum(a => a.ToDouble() * a.ToDouble()));
        var steps = Math.Max(0, (int)Math.Ceiling(Math.Log2(Math.Max(norm, 1e-300))) + 4);
        var scaled = Scale(Math.ScaleB(1d, -steps), x);

        var result = Scalar(Float128.One);
        var term = result;
        for (var k = 1; k <= 24; k++)
        {
            term = Scale(Float128.One / k, Gp(term, scaled));
            result = Combine(Float128.One, result, Float128.One, term);
        }

        for (var i = 0; i < steps; i++)
            result = Gp(result, result);

        return result;
    }

    // -----------------------------------------------------------------------------------------------------------------
    // Conversion
    // -----------------------------------------------------------------------------------------------------------------

    /// <summary>The multivector as a one-column value for the accuracy harness.</summary>
    public static MatrixValue Value(Float128[] x, double naturalScale = double.NaN)
    {
        var column = new Float128Matrix(x.Length, 1);
        for (var i = 0; i < x.Length; i++)
            column[i, 0] = x[i];

        return new MatrixValue(column, naturalScale);
    }

    /// <summary>The coordinates of the vector part as an n×1 matrix.</summary>
    public Float128Matrix VectorPart(Float128[] x)
    {
        var column = new Float128Matrix(Dimensions, 1);
        for (var i = 0; i < Dimensions; i++)
            column[i, 0] = x[1 << i];

        return column;
    }

    /// <summary>The dense array of a library multivector.</summary>
    public Float128[] FromMultivector(XGaFloat64Multivector mv)
    {
        var result = Zero();
        foreach (var (id, scalar) in mv.IdScalarPairs)
            result[id.ToInt32()] = scalar;

        return result;
    }

    /// <summary>The library multivector with the rounded terms of a dense array.</summary>
    public XGaFloat64Multivector ToMultivector(XGaFloat64Processor processor, MathNet.Numerics.LinearAlgebra.Vector<double> x)
    {
        var composer = processor.CreateMultivectorComposer();
        for (var i = 0; i < Size; i++)
            if (x[i] != 0d)
                composer.SetTerm((IndexSet)i, x[i]);

        return composer.GetMultivector();
    }
}
