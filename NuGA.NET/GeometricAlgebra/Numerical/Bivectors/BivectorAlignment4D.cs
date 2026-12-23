using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Numerical.Bivectors;

/// <summary>
/// Computes the shortest rotation of 4D Euclidean space taking one bivector to another, as two
/// commuting simple rotations in completely orthogonal planes.
/// </summary>
/// <remarks>
/// <para>
/// A 4D bivector is the sum of a self-dual part p on the basis (e12 + e34, e13 - e24, e14 + e23)
/// and an anti-self-dual part m on the basis (e12 - e34, e13 + e24, e14 - e23). Rotations of 4D
/// space act on p and m as two independent 3D rotations, so the problem reduces to finding the
/// smallest rotation between two pairs of 3D vectors.
/// </para>
/// <para>
/// If the 3D rotations have the angles A, B and the unit axes n, k, then the 4D rotation is made
/// of the simple rotations with angles (A + B) / 2 and (A - B) / 2 in the planes of the unit
/// 2-blades given by the pairs (n / 2, k / 2) and (n / 2, -k / 2). All angles come from
/// <c>atan2</c>, so the result is accurate for nearly equal and nearly opposite bivectors.
/// </para>
/// <para>
/// Bivectors are arrays of the scalars of (e12, e13, e14, e23, e24, e34). The rotor of a simple
/// rotation is cos(angle / 2) + sin(angle / 2) P, with P the unit 2-blade of its plane.
/// </para>
/// </remarks>
internal static class BivectorAlignment4D
{
    /// <summary>
    /// The relative difference allowed between the magnitudes of the (anti-)self-dual parts of
    /// the two unit bivectors.
    /// </summary>
    private const double CongruenceTolerance = 1e-8;


    /// <summary>
    /// Computes the two simple rotations taking the direction of the first bivector to the
    /// direction of the second one.
    /// </summary>
    /// <param name="b1">The non-zero source bivector.</param>
    /// <param name="b2">The non-zero target bivector.</param>
    /// <returns>The unit 2-blades of the two planes, with the rotation angle in each plane.</returns>
    /// <exception cref="ArgumentException">
    /// Thrown if a bivector is zero, or if no rotation takes one bivector to the other. This never
    /// happens for two simple bivectors.
    /// </exception>
    internal static (double[] Plane1, double Angle1, double[] Plane2, double Angle2) GetSimpleRotations(double[] b1, double[] b2)
    {
        b1 = Normalize(b1);
        b2 = Normalize(b2);

        var (p1, m1) = Split(b1);
        var (p2, m2) = Split(b2);

        if (Math.Abs(Norm(p1) - Norm(p2)) > CongruenceTolerance || Math.Abs(Norm(m1) - Norm(m2)) > CongruenceTolerance)
            throw new ArgumentException("No rotation takes the first bivector to the second one");

        // The products of the self-dual basis elements have the opposite handedness of
        // those of the anti-self-dual ones
        var (axisP, angleP) = GetRotation(p2, p1);
        var (axisM, angleM) = GetRotation(m1, m2);

        return (
            Join(axisP, axisM, 0.5),
            0.5 * (angleP + angleM),
            Join(axisP, [-axisM[0], -axisM[1], -axisM[2]], 0.5),
            0.5 * (angleP - angleM)
        );
    }

    /// <summary>
    /// Computes two orthonormal vectors u, v with u ^ v equal to a unit 2-blade.
    /// </summary>
    /// <param name="plane">The unit 2-blade.</param>
    /// <returns>The two vectors.</returns>
    internal static (double[] U, double[] V) GetPlaneBasis(double[] plane)
    {
        var s = ToSkewMatrix(plane);

        // The columns of the matrix are in the plane, take the largest one
        var maxNorm = 0d;
        double[] u = null;

        for (var j = 0; j < 4; j++)
        {
            var column = new[] { s[0, j], s[1, j], s[2, j], s[3, j] };
            var norm = Norm(column);

            if (norm <= maxNorm) continue;

            maxNorm = norm;
            u = column;
        }

        if (u is null)
            throw new ArgumentException("The 2-blade is zero");

        for (var i = 0; i < 4; i++)
            u[i] /= maxNorm;

        // v = u << (u ^ v), which is the product of the transposed matrix with u
        var v = new double[4];

        for (var i = 0; i < 4; i++)
            for (var j = 0; j < 4; j++)
                v[i] += s[j, i] * u[j];

        return (u, v);
    }

    /// <summary>
    /// The matrix with element (i, j) equal to the scalar of e_i ^ e_j.
    /// </summary>
    /// <param name="b">The bivector.</param>
    /// <returns>The skew-symmetric matrix.</returns>
    internal static double[,] ToSkewMatrix(IReadOnlyList<double> b)
    {
        return new[,]
        {
            { 0d, b[0], b[1], b[2] },
            { -b[0], 0d, b[3], b[4] },
            { -b[1], -b[3], 0d, b[5] },
            { -b[2], -b[4], -b[5], 0d }
        };
    }

    /// <summary>
    /// The matrix of the simple rotation by an angle in a plane, acting on column vectors:
    /// I + sin(angle) S + (1 - cos(angle)) S^2, with S the matrix of the unit 2-blade.
    /// </summary>
    /// <param name="plane">The unit 2-blade of the plane.</param>
    /// <param name="angle">The angle in radians.</param>
    /// <returns>The rotation matrix.</returns>
    internal static double[,] ToRotationMatrix(double[] plane, double angle)
    {
        var s = ToSkewMatrix(plane);
        var sinHalfAngle = Math.Sin(0.5 * angle);
        var c1 = Math.Sin(angle);
        var c2 = 2 * sinHalfAngle * sinHalfAngle;

        var matrix = new double[4, 4];

        for (var i = 0; i < 4; i++)
            for (var j = 0; j < 4; j++)
            {
                var square = 0d;

                for (var k = 0; k < 4; k++)
                    square += s[i, k] * s[k, j];

                matrix[i, j] = (i == j ? 1d : 0d) + c1 * s[i, j] + c2 * square;
            }

        return matrix;
    }


    private static double Norm(double[] v)
    {
        var norm = 0d;

        foreach (var s in v)
            norm = norm.Hypot(s);

        return norm;
    }

    private static double[] Normalize(double[] v)
    {
        var norm = Norm(v);

        if (!(norm > 0) || !double.IsFinite(norm))
            throw new ArgumentException("The bivectors must be finite and non-zero");

        return Array.ConvertAll(v, s => s / norm);
    }

    private static (double[] SelfDual, double[] AntiSelfDual) Split(double[] b)
    {
        return (
            [b[0] + b[5], b[1] - b[4], b[2] + b[3]],
            [b[0] - b[5], b[1] + b[4], b[2] - b[3]]
        );
    }

    private static double[] Join(double[] p, double[] m, double scalingFactor)
    {
        return
        [
            scalingFactor * (p[0] + m[0]),
            scalingFactor * (p[1] + m[1]),
            scalingFactor * (p[2] + m[2]),
            scalingFactor * (p[2] - m[2]),
            scalingFactor * (m[1] - p[1]),
            scalingFactor * (p[0] - m[0])
        ];
    }

    private static double[] Cross(double[] u, double[] v)
    {
        return
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0]
        ];
    }

    /// <summary>
    /// The unit axis, and the angle in [0, pi], of the smallest 3D rotation taking the
    /// direction of u to the direction of v.
    /// </summary>
    private static (double[] Axis, double Angle) GetRotation(double[] u, double[] v)
    {
        var uNorm = Norm(u);
        var vNorm = Norm(v);

        // Parts this small are rounding noise in a unit bivector, and need no rotation
        if (uNorm <= CongruenceTolerance || vNorm <= CongruenceTolerance)
            return ([1d, 0d, 0d], 0d);

        u = Array.ConvertAll(u, s => s / uNorm);
        v = Array.ConvertAll(v, s => s / vNorm);

        var axis = Cross(u, v);
        var sinAngle = Norm(axis);
        var cosAngle = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        var angle = Math.Atan2(sinAngle, cosAngle);

        // For nearly parallel vectors, get the axis from their short sum or difference
        // to keep it accurately orthogonal to both
        var sign = cosAngle < 0 ? 1d : -1d;
        double[] w = [v[0] + sign * u[0], v[1] + sign * u[1], v[2] + sign * u[2]];

        axis = Cross(u, w);
        var axisNorm = Norm(axis);

        if (axisNorm == 0d)
        {
            // The vectors are parallel: any normal to them is an axis
            var k = 0;
            if (Math.Abs(u[1]) < Math.Abs(u[k])) k = 1;
            if (Math.Abs(u[2]) < Math.Abs(u[k])) k = 2;

            var e = new double[3];
            e[k] = 1d;

            axis = Cross(u, e);
            axisNorm = Norm(axis);
        }

        return (Array.ConvertAll(axis, s => s / axisNorm), angle);
    }
}
