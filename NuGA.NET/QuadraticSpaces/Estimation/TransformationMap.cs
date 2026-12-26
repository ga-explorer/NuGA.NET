using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.Matrices.MatrixFunctions;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;

namespace NuGA.NET.QuadraticSpaces.Estimation;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The transformations that a fit can use.</summary>
public enum TransformationGroup
{
    /// <summary>Translations.</summary>
    Translation,

    /// <summary>Rotations about the origin.</summary>
    Rotation,

    /// <summary>Rotations and translations.</summary>
    Rigid,

    /// <summary>Rotations, translations and a uniform scaling.</summary>
    Similarity,

    /// <summary>All conformal maps that keep the orientation.</summary>
    Conformal
}

/// <summary>Conformal maps as matrices on the null coordinates (v, w, s) of the vectors v + w·e_o + s·e_∞.</summary>
internal static class TransformationMap
{
    /// <summary>The velocity fields of the generators of a group.</summary>
    public static VelocityField[] GetGenerators(TransformationGroup group, int n)
    {
        var fields = new List<VelocityField>();
        DenseVector Unit(int i) => new(n) { [i] = 1 };

        if (group != TransformationGroup.Rotation)
            for (var i = 0; i < n; i++) fields.Add(VelocityField.OfLinear(Unit(i)));
        if (group != TransformationGroup.Translation)
            for (var i = 0; i < n; i++)
                for (var j = i + 1; j < n; j++)
                    fields.Add(VelocityField.OfAngular(new DenseMatrix(n, n) { [i, j] = -1, [j, i] = 1 }));
        if (group is TransformationGroup.Similarity or TransformationGroup.Conformal)
            fields.Add(VelocityField.OfLinear(new DenseVector(n), 1));
        if (group == TransformationGroup.Conformal)
            for (var i = 0; i < n; i++) fields.Add(VelocityField.OfSpecial(Unit(i)));

        return fields.ToArray();
    }

    /// <summary>The sum of the fields with the given factors.</summary>
    public static VelocityField Combine(VelocityField[] fields, RealVector factors)
    {
        var sum = fields[0].Times(factors[0]);
        for (var k = 1; k < fields.Length; k++) sum = sum.Plus(fields[k].Times(factors[k]));

        return sum;
    }

    /// <summary>The exponential of the generator of a field.</summary>
    public static RealMatrix Exp(VelocityField f)
    {
        var n = f.Linear.Count;
        var m = new DenseMatrix(n + 2, n + 2);
        m.SetSubMatrix(0, 0, f.Angular);
        for (var i = 0; i < n; i++)
        {
            (m[i, n], m[i, n + 1]) = (f.Linear[i], f.Special[i]);
            (m[n, i], m[n + 1, i]) = (f.Special[i], f.Linear[i]);
        }

        (m[n, n], m[n + 1, n + 1]) = (-f.Scale, f.Scale);

        return m.ExpViaPade().Result;
    }

    /// <summary>The adjoint of a matrix in the metric of the null coordinates. It is the inverse of a conformal map.</summary>
    public static RealMatrix Adjoint(RealMatrix m)
    {
        var n = m.RowCount - 2;
        int Swap(int i) => i < n ? i : 2 * n + 1 - i;
        double Sign(int i) => i < n ? 1 : -1;

        return DenseMatrix.Create(n + 2, n + 2, (i, j) => Sign(i) * Sign(j) * m[Swap(j), Swap(i)]);
    }

    /// <summary>The map x ↦ s·R·x + t.</summary>
    public static RealMatrix OfMotion(EuclideanMotion motion)
    {
        var (r, t, s) = motion;
        var n = t.Count;
        var m = new DenseMatrix(n + 2, n + 2);
        m.SetSubMatrix(0, 0, r);
        m.SetColumn(n, 0, n, t / s);
        m.SetRow(n + 1, 0, n, r.TransposeThisAndMultiply(t));
        (m[n, n], m[n + 1, n], m[n + 1, n + 1]) = (1 / s, 0.5 * t.DotProduct(t) / s, s);

        return m;
    }

    /// <summary>The map x ↦ s·R·x + t of a matrix that is a similarity.</summary>
    public static EuclideanMotion ToMotion(RealMatrix m)
    {
        var n = m.RowCount - 2;

        return new EuclideanMotion(m.SubMatrix(0, n, 0, n), m.Column(n, 0, n) / m[n, n], 1 / m[n, n]);
    }

    /// <summary>The rotation R with the largest tr(Rᵀ·M).</summary>
    public static RealMatrix NearestRotation(RealMatrix m)
    {
        var svd = m.SafeSvd();
        var u = svd.U.Clone();
        if (u.Determinant() * svd.VT.Determinant() < 0) u.SetColumn(m.RowCount - 1, -u.Column(m.RowCount - 1));

        return u * svd.VT;
    }

    /// <summary>A fixed set of rotations that covers the group, with the identity first.</summary>
    public static List<RealMatrix> GetRotations(int n, int count = 12)
    {
        if (n == 2)
            return Enumerable.Range(0, 6).Select(k =>
            {
                var (sin, cos) = Math.SinCos(Math.PI / 3 * k);

                return (RealMatrix)DenseMatrix.OfArray(new[,] { { cos, -sin }, { sin, cos } });
            }).ToList();

        List<RealMatrix> result = [DenseMatrix.CreateIdentity(n)];
        if (n == 1) return result;

        // The fractions of k²φ look random, and every language gives the same numbers.
        var k = 0d;
        while (result.Count < count)
        {
            var candidates = Enumerable.Range(0, 20).Select(_ =>
            {
                var m = new DenseMatrix(n, n);
                for (var i = 0; i < n; i++)
                    for (var j = 0; j < n; j++)
                    {
                        k++;
                        m[i, j] = k * k * 0.6180339887498949 % 1 - 0.5;
                    }

                return NearestRotation(m);
            }).ToArray();
            // The candidate farthest from the rotations so far.
            result.Add(candidates.MinBy(c => result.Max(r => c.PointwiseMultiply(r).RowSums().Sum()))!);
        }

        return result;
    }
}
