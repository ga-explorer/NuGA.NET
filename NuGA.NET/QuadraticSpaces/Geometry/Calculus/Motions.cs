using MathNet.Numerics.LinearAlgebra.Double;

namespace NuGA.NET.QuadraticSpaces.Geometry.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// The velocity field v(y) = a + Ω·y + λ·y + ½|y|²·b − (b·y)·y of the image points y of a conformal map that changes with a
/// parameter. Rigid motions have λ = 0 and b = 0. CGA and PGA store the same field as different bivectors, so the rate rules
/// of the geometric spaces first find the field and then write it in their own coordinates.
/// </summary>
internal readonly record struct VelocityField(RealVector Linear, RealMatrix Angular, double Scale, RealVector Special)
{
    public static VelocityField OfLinear(RealVector a, double scale = 0)
        => new(a, new DenseMatrix(a.Count, a.Count), scale, new DenseVector(a.Count));

    public static VelocityField OfAngular(RealMatrix w, double scale = 0)
        => new(new DenseVector(w.RowCount), w, scale, new DenseVector(w.RowCount));

    public static VelocityField OfSpecial(RealVector b)
        => new(new DenseVector(b.Count), new DenseMatrix(b.Count, b.Count), 0, b);

    public VelocityField Times(double s) => new(s * Linear, s * Angular, s * Scale, s * Special);

    public VelocityField Plus(VelocityField f) => new(Linear + f.Linear, Angular + f.Angular, Scale + f.Scale, Special + f.Special);

    /// <summary>The velocity of a point.</summary>
    public RealVector At(RealVector y) => Linear + Angular * y + (Scale - Special.DotProduct(y)) * y + 0.5 * y.DotProduct(y) * Special;

    /// <summary>The field of the map followed by the translation by t, for a field without special part.</summary>
    public VelocityField AfterTranslation(RealVector t, RealVector dt) => this with { Linear = Linear + dt - Angular * t - Scale * t };

    /// <summary>The field of the rotation R about the point p, for R′ = Ω·R.</summary>
    public static VelocityField AboutPoint(RealMatrix w, RealMatrix r, RealVector p, RealVector dp)
        => OfAngular(w).AfterTranslation(p - r * p, dp - r * dp - w * (r * p));

    /// <summary>The field of the motion x ↦ R·(M₁x) + t, where this field belongs to the second motion.</summary>
    public VelocityField After(RealMatrix r, RealVector t, VelocityField first)
    {
        var w = (r * first.Angular).TransposeAndMultiply(r);

        return this with { Linear = Linear + r * first.Linear - w * t, Angular = Angular + w };
    }
}

/// <summary>Rotations and reflections with their rates.</summary>
internal static class Motions
{
    public static RealVector Cross(RealVector a, RealVector b) => DenseVector.OfArray(
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0]
    ]);

    /// <summary>The matrix of x ↦ w × x.</summary>
    private static DenseMatrix CrossMatrix(RealVector w) => DenseMatrix.OfArray(new[,]
    {
        { 0, -w[2], w[1] },
        { w[2], 0, -w[0] },
        { -w[1], w[0], 0 }
    });

    /// <summary>The rate of x/|x| times |x|, for the unit vector and the rate of x divided by |x|.</summary>
    public static RealVector Perpendicular(RealVector unit, RealVector rate) => rate - rate.DotProduct(unit) * unit;

    private static RealMatrix Wedge(RealVector v, RealVector u) => v.OuterProduct(u) - u.OuterProduct(v);

    /// <summary>The rotation by an angle in the plane of u and v, from u towards v, and its angular rates R′ = Ω·R.</summary>
    public static (RealMatrix Rotation, RealMatrix[] Rates) PlaneRotation(
        RealVector u, RealVector[] du, RealVector v, RealVector[] dv, double angle, double[] rates, double tolerance = 0)
    {
        var b = Wedge(v, u);
        var size = b.FrobeniusNorm() / Math.Sqrt(2);
        if (!(size > tolerance))
            throw new ArgumentException("The vectors must span a plane.");

        var j = b / size;
        var (sin, versed) = (Math.Sin(angle), Versed(angle));
        var r = DenseMatrix.CreateIdentity(u.Count) + sin * j + versed * (j * j);

        return (r, rates.Select((rate, p) =>
        {
            var dj = (Wedge(dv[p], u) + Wedge(v, du[p])) / size;
            dj -= 0.5 * dj.PointwiseMultiply(j).RowSums().Sum() * j;
            // The part of dR that moves the angle is θ′·J·R, so only the rate of the plane goes through Rᵀ.
            var w = (sin * dj + versed * (dj * j + j * dj)).TransposeAndMultiply(r);

            return rate * j + 0.5 * (w - w.Transpose());
        }).ToArray());
    }

    private static double Versed(double angle) => 2 * Math.Sin(0.5 * angle) * Math.Sin(0.5 * angle);

    /// <summary>The right-handed rotation about an axis in three dimensions, and its angular rates.</summary>
    public static (RealMatrix Rotation, RealMatrix[] Rates) AxisRotation(
        RealVector axis, RealVector[] daxis, double angle, double[] rates, double tolerance)
    {
        var size = axis.L2Norm();
        if (!(size > tolerance))
            throw new ArgumentException("Axis direction cannot be zero.");

        var d = axis / size;
        var (sin, versed) = (Math.Sin(angle), Versed(angle));
        var k = CrossMatrix(d);

        return (DenseMatrix.CreateIdentity(3) + sin * k + versed * (k * k), rates.Select((rate, p) =>
        {
            var dd = Perpendicular(d, daxis[p] / size);

            return (RealMatrix)CrossMatrix(rate * d + sin * dd + versed * Cross(d, dd));
        }).ToArray());
    }

    /// <summary>The reflection in the plane n·x = δ: its matrix, its translation part and its velocity fields.</summary>
    public static (RealMatrix Matrix, RealVector Translation, VelocityField[] Fields) PlaneReflection(
        RealVector normal, RealVector[] dnormal, double distance, double[] ddistance)
    {
        var size = normal.L2Norm();
        if (size == 0)
            throw new ArgumentException("Plane normal cannot be zero.");

        var n = normal / size;
        var d = distance / size;

        return (DenseMatrix.CreateIdentity(n.Count) - 2 * n.OuterProduct(n), 2 * d * n, ddistance.Select((rate, p) =>
        {
            var dn = dnormal[p] / size;
            var along = dn.DotProduct(n);
            dn -= along * n;

            return VelocityField.OfAngular(2 * Wedge(dn, n)) with { Linear = 2 * ((rate / size - along * d) * n - d * dn) };
        }).ToArray());
    }
}
