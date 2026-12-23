using NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Rotation;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Frames.Space3D;

/// <summary>
/// Extension and helper methods for frame interpolation values.
/// </summary>
public static class LinFloat64FrameInterpolationUtils
{
    /// <summary>
    /// Interpolates the given value by rotation.
    /// </summary>
    /// <param name="t">The t.</param>
    /// <param name="u1">The first u.</param>
    /// <param name="u2">The second u.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector3D InterpolateByRotation(this double t, LinFloat64Vector3D u1, LinFloat64Vector3D u2, double tolerance = Float64Utils.DefaultTolerance)
    {
        var u1Zero = LinFloat64Vector3DUtils.L2Norm(u1) < tolerance;
        var u2Zero = LinFloat64Vector3DUtils.L2Norm(u2) < tolerance;

        // A zero vector has no direction: use the other vector, or an arbitrary one
        if (u1Zero) return u2Zero ? LinFloat64Vector3D.E1 : u2.ToUnitLinVector3D();
        if (u2Zero) return u1.ToUnitLinVector3D();

        var rotation = LinFloat64PlanarRotation3D.CreateFromRotatedVector(u1, u2);

        // u(t) = cos(tθ) b1 + sin(tθ) b2 in the orthonormal basis of the rotation plane
        var (sin, cos) = Math.SinCos(t * rotation.RotationAngle.RadiansValue);

        return (cos * rotation.BasisVector1 + sin * rotation.BasisVector2).ToUnitLinVector3D();
    }

    /// <summary>
    /// Returns a 3x3 rotation matrix R (double[3,3]) such that
    /// R * u1 = interpolated vector = rotate(u1, axis n, angle = theta * t)
    /// </summary>
    /// <param name="t">The t.</param>
    /// <param name="u1">The first u.</param>
    /// <param name="u2">The second u.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns>The result.</returns>
    public static double[,] GetRotationMatrixInterpolation(this double t, LinFloat64Vector3D u1, LinFloat64Vector3D u2, double tolerance = Float64Utils.DefaultTolerance)
    {
        var matrix = new double[,]
        {
            { 1, 0, 0 },
            { 0, 1, 0 },
            { 0, 0, 1 }
        };

        // A zero vector has no direction, so there is no meaningful rotation
        if (LinFloat64Vector3DUtils.L2Norm(u1) < tolerance || LinFloat64Vector3DUtils.L2Norm(u2) < tolerance)
            return matrix;

        var rotation = LinFloat64PlanarRotation3D.CreateFromRotatedVector(u1, u2);
        var a = rotation.BasisVector1;
        var b = rotation.BasisVector2;

        // I + (cos(tθ) - 1) (a aᵀ + b bᵀ) + sin(tθ) (b aᵀ - a bᵀ), with cos - 1 = -2 sin²(tθ/2)
        var angle = t * rotation.RotationAngle.RadiansValue;
        var halfSin = Math.Sin(0.5d * angle);
        var c = -2d * halfSin * halfSin;
        var s = Math.Sin(angle);

        for (var i = 0; i < 3; i++)
            for (var j = 0; j < 3; j++)
                matrix[i, j] += c * (a[i] * a[j] + b[i] * b[j]) + s * (b[i] * a[j] - a[i] * b[j]);

        return matrix;
    }



    /// <summary>
    /// This is most suitable for animations
    /// </summary>
    /// <param name="frame">The frame.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns>The result.</returns>
    public static Triplet<LinFloat64Vector3D> ToSmoothOrthonormalFrame(this ITriplet<LinFloat64Vector3D> frame, double tolerance = Float64Utils.DefaultTolerance)
    {
        var (u1, v1, w1) = frame.ToTriplet();

        // --- Step 1: Normalize u1 with smooth fallback ---
        var uLen = u1.L2Norm();
        LinFloat64Vector3D u2;

        if (uLen > tolerance)
        {
            var invLen = 1.0 / uLen;
            u2 = LinFloat64Vector3D.Create(u1.X * invLen, u1.Y * invLen, u1.Z * invLen);
        }
        else
        {
            var fallback = (v1.L2NormSquared() > w1.L2NormSquared() ? v1 : w1);
            if (fallback.L2NormSquared() < tolerance)
                fallback = LinFloat64Vector3D.Create(1, 0, 0);

            var blend = SafeAxis(fallback);
            var uBlend = LinFloat64Vector3D.Create(
                fallback.X + blend.X,
                fallback.Y + blend.Y,
                fallback.Z + blend.Z
            );
            var invLen = 1.0 / Math.Sqrt(uBlend.X * uBlend.X + uBlend.Y * uBlend.Y + uBlend.Z * uBlend.Z);
            u2 = LinFloat64Vector3D.Create(uBlend.X * invLen, uBlend.Y * invLen, uBlend.Z * invLen);
        }

        // --- Step 2: Build v2 (orthogonalized & blended) ---
        var uvDot = v1.X * u2.X + v1.Y * u2.Y + v1.Z * u2.Z;
        var vx = v1.X - uvDot * u2.X;
        var vy = v1.Y - uvDot * u2.Y;
        var vz = v1.Z - uvDot * u2.Z;
        var vLen = Math.Sqrt(vx * vx + vy * vy + vz * vz);

        LinFloat64Vector3D v2;
        if (vLen > tolerance)
        {
            var invLen = 1.0 / vLen;
            v2 = LinFloat64Vector3D.Create(vx * invLen, vy * invLen, vz * invLen);
        }
        else
        {
            var fallback = SafeAxis(u2);
            var blend = LinFloat64Vector3D.Create(
                v1.X + fallback.X,
                v1.Y + fallback.Y,
                v1.Z + fallback.Z
            );
            var buDot = blend.X * u2.X + blend.Y * u2.Y + blend.Z * u2.Z;
            blend = LinFloat64Vector3D.Create(blend.X - buDot * u2.X, blend.Y - buDot * u2.Y, blend.Z - buDot * u2.Z);
            var lenB = Math.Sqrt(blend.X * blend.X + blend.Y * blend.Y + blend.Z * blend.Z);
            var invLenB = 1.0 / lenB;
            v2 = LinFloat64Vector3D.Create(blend.X * invLenB, blend.Y * invLenB, blend.Z * invLenB);
        }

        // --- Step 3: Build w2 (cross with blending) ---
        var wx = u2.Y * v2.Z - u2.Z * v2.Y;
        var wy = u2.Z * v2.X - u2.X * v2.Z;
        var wz = u2.X * v2.Y - u2.Y * v2.X;
        var wLen = Math.Sqrt(wx * wx + wy * wy + wz * wz);

        LinFloat64Vector3D w2;
        if (wLen > tolerance)
        {
            var invLen = 1.0 / wLen;
            w2 = LinFloat64Vector3D.Create(wx * invLen, wy * invLen, wz * invLen);
        }
        else
        {
            // Blend with original w1
            var wuDot = w1.X * u2.X + w1.Y * u2.Y + w1.Z * u2.Z;
            var wvDot = w1.X * v2.X + w1.Y * v2.Y + w1.Z * v2.Z;
            var wOrthoX = w1.X - wuDot * u2.X - wvDot * v2.X;
            var wOrthoY = w1.Y - wuDot * u2.Y - wvDot * v2.Y;
            var wOrthoZ = w1.Z - wuDot * u2.Z - wvDot * v2.Z;

            var lenOrtho = Math.Sqrt(wOrthoX * wOrthoX + wOrthoY * wOrthoY + wOrthoZ * wOrthoZ);
            if (lenOrtho < tolerance)
            {
                // Final smooth fallback: u2 × safeAxis
                var fallback = SafeAxis(u2);
                wx = u2.Y * fallback.Z - u2.Z * fallback.Y;
                wy = u2.Z * fallback.X - u2.X * fallback.Z;
                wz = u2.X * fallback.Y - u2.Y * fallback.X;
                var invLenF = 1.0 / Math.Sqrt(wx * wx + wy * wy + wz * wz);
                w2 = LinFloat64Vector3D.Create(wx * invLenF, wy * invLenF, wz * invLenF);
            }
            else
            {
                var invLenO = 1.0 / lenOrtho;
                w2 = LinFloat64Vector3D.Create(wOrthoX * invLenO, wOrthoY * invLenO, wOrthoZ * invLenO);
            }
        }

        return new Triplet<LinFloat64Vector3D>(u2, v2, w2);

        // --- Helper: Safe axis for fallback ---
        static LinFloat64Vector3D SafeAxis(LinFloat64Vector3D refVec)
        {
            if (Math.Abs(refVec.X) < Math.Abs(refVec.Y) && Math.Abs(refVec.X) < Math.Abs(refVec.Z))
                return LinFloat64Vector3D.Create(1, 0, 0);
            if (Math.Abs(refVec.Y) < Math.Abs(refVec.Z))
                return LinFloat64Vector3D.Create(0, 1, 0);
            return LinFloat64Vector3D.Create(0, 0, 1);
        }
    }

    /// <summary>
    /// Interpolate two orthonormal frames
    /// </summary>
    /// <param name="t">The t.</param>
    /// <param name="frame1">The first frame.</param>
    /// <param name="frame2">The second frame.</param>
    /// <returns>The result.</returns>
    public static Pair<LinFloat64Vector3D> InterpolateOrthonormalFrames(this double t, IPair<LinFloat64Vector3D> frame1, IPair<LinFloat64Vector3D> frame2)
    {
        // Relative rotation: rotationMatrix = B2 * B1^T
        //var rotationMatrix = Multiply(B2, Transpose(B1));
        var rotationMatrix =
            frame1.GetFrameToFrameRotationMatrix(frame2);

        // Convert to quaternion
        var q = RotationMatrixToQuaternion(rotationMatrix);

        // Slerp between identity (1,0,0,0) and q
        var qSlerp = Slerp([1, 0, 0, 0], q, t);

        // Convert interpolated quaternion back to rotation matrix
        rotationMatrix = QuaternionToRotationMatrix(qSlerp);

        // Apply final rotation matrix to frame1 (matrix-free)
        return frame1.MapFrameUsing(rotationMatrix);
    }

    /// <summary>
    /// Interpolate two orthonormal frames
    /// </summary>
    /// <param name="t">The t.</param>
    /// <param name="frame1">The first frame.</param>
    /// <param name="frame2">The second frame.</param>
    /// <returns>The result.</returns>
    public static Triplet<LinFloat64Vector3D> InterpolateOrthonormalFrames(this double t, ITriplet<LinFloat64Vector3D> frame1, ITriplet<LinFloat64Vector3D> frame2)
    {
        // Relative rotation: rotationMatrix = B2 * B1^T
        //var rotationMatrix = Multiply(B2, Transpose(B1));
        var rotationMatrix =
            frame1.GetFrameToFrameRotationMatrix(frame2);

        // Convert to quaternion
        var q = RotationMatrixToQuaternion(rotationMatrix);

        // Slerp between identity (1,0,0,0) and q
        var qSlerp = Slerp([1, 0, 0, 0], q, t);

        // Convert interpolated quaternion back to rotation matrix
        rotationMatrix = QuaternionToRotationMatrix(qSlerp);

        // Apply final rotation matrix to frame1 (matrix-free)
        return frame1.MapFrameUsing(rotationMatrix);
    }

    /// <summary>
    /// Gets the frame to frame rotation matrix.
    /// </summary>
    /// <param name="frame1">The first frame.</param>
    /// <param name="frame2">The second frame.</param>
    /// <returns>The result.</returns>
    public static double[,] GetFrameToFrameRotationMatrix(this IPair<LinFloat64Vector3D> frame1, IPair<LinFloat64Vector3D> frame2)
    {
        var (u1, v1) = frame1.ToPair();
        var (u2, v2) = frame2.ToPair();

        var w1 = u1.VectorUnitCross(v1);
        var w2 = u2.VectorUnitCross(v2);

        // Relative rotation: rotationMatrix = B2 * B1^T
        //var rotationMatrix = Multiply(B2, Transpose(B1));
        var rotationMatrix = new double[3, 3];

        // Row 0
        rotationMatrix[0, 0] = u2.X * u1.X + v2.X * v1.X + w2.X * w1.X;
        rotationMatrix[0, 1] = u2.X * u1.Y + v2.X * v1.Y + w2.X * w1.Y;
        rotationMatrix[0, 2] = u2.X * u1.Z + v2.X * v1.Z + w2.X * w1.Z;

        // Row 1
        rotationMatrix[1, 0] = u2.Y * u1.X + v2.Y * v1.X + w2.Y * w1.X;
        rotationMatrix[1, 1] = u2.Y * u1.Y + v2.Y * v1.Y + w2.Y * w1.Y;
        rotationMatrix[1, 2] = u2.Y * u1.Z + v2.Y * v1.Z + w2.Y * w1.Z;

        // Row 2
        rotationMatrix[2, 0] = u2.Z * u1.X + v2.Z * v1.X + w2.Z * w1.X;
        rotationMatrix[2, 1] = u2.Z * u1.Y + v2.Z * v1.Y + w2.Z * w1.Y;
        rotationMatrix[2, 2] = u2.Z * u1.Z + v2.Z * v1.Z + w2.Z * w1.Z;

        return rotationMatrix;
    }

    /// <summary>
    /// Gets the frame to frame rotation matrix.
    /// </summary>
    /// <param name="frame1">The first frame.</param>
    /// <param name="frame2">The second frame.</param>
    /// <returns>The result.</returns>
    public static double[,] GetFrameToFrameRotationMatrix(this ITriplet<LinFloat64Vector3D> frame1, ITriplet<LinFloat64Vector3D> frame2)
    {
        var (u1, v1, w1) = frame1.ToTriplet();
        var (u2, v2, w2) = frame2.ToTriplet();

        // Relative rotation: rotationMatrix = B2 * B1^T
        //var rotationMatrix = Multiply(B2, Transpose(B1));
        var rotationMatrix = new double[3, 3];

        // Row 0
        rotationMatrix[0, 0] = u2.X * u1.X + v2.X * v1.X + w2.X * w1.X;
        rotationMatrix[0, 1] = u2.X * u1.Y + v2.X * v1.Y + w2.X * w1.Y;
        rotationMatrix[0, 2] = u2.X * u1.Z + v2.X * v1.Z + w2.X * w1.Z;

        // Row 1
        rotationMatrix[1, 0] = u2.Y * u1.X + v2.Y * v1.X + w2.Y * w1.X;
        rotationMatrix[1, 1] = u2.Y * u1.Y + v2.Y * v1.Y + w2.Y * w1.Y;
        rotationMatrix[1, 2] = u2.Y * u1.Z + v2.Y * v1.Z + w2.Y * w1.Z;

        // Row 2
        rotationMatrix[2, 0] = u2.Z * u1.X + v2.Z * v1.X + w2.Z * w1.X;
        rotationMatrix[2, 1] = u2.Z * u1.Y + v2.Z * v1.Y + w2.Z * w1.Y;
        rotationMatrix[2, 2] = u2.Z * u1.Z + v2.Z * v1.Z + w2.Z * w1.Z;

        return rotationMatrix;
    }

    /// <summary>
    /// Maps the frame using.
    /// </summary>
    /// <param name="frame">The frame.</param>
    /// <param name="matrix">The matrix.</param>
    /// <returns>The result.</returns>
    public static Pair<LinFloat64Vector3D> MapFrameUsing(this IPair<LinFloat64Vector3D> frame, double[,] matrix)
    {
        var (u1, v1) = frame.ToPair();

        var u = LinFloat64Vector3D.Create(
            matrix[0, 0] * u1.X + matrix[0, 1] * u1.Y + matrix[0, 2] * u1.Z,
            matrix[1, 0] * u1.X + matrix[1, 1] * u1.Y + matrix[1, 2] * u1.Z,
            matrix[2, 0] * u1.X + matrix[2, 1] * u1.Y + matrix[2, 2] * u1.Z
        );

        var v = LinFloat64Vector3D.Create(
            matrix[0, 0] * v1.X + matrix[0, 1] * v1.Y + matrix[0, 2] * v1.Z,
            matrix[1, 0] * v1.X + matrix[1, 1] * v1.Y + matrix[1, 2] * v1.Z,
            matrix[2, 0] * v1.X + matrix[2, 1] * v1.Y + matrix[2, 2] * v1.Z
        );

        return new Pair<LinFloat64Vector3D>(u, v);
    }

    /// <summary>
    /// Maps the frame using.
    /// </summary>
    /// <param name="frame">The frame.</param>
    /// <param name="matrix">The matrix.</param>
    /// <returns>The result.</returns>
    public static Triplet<LinFloat64Vector3D> MapFrameUsing(this ITriplet<LinFloat64Vector3D> frame, double[,] matrix)
    {
        var (u1, v1, w1) = frame.ToTriplet();

        var u = LinFloat64Vector3D.Create(
            matrix[0, 0] * u1.X + matrix[0, 1] * u1.Y + matrix[0, 2] * u1.Z,
            matrix[1, 0] * u1.X + matrix[1, 1] * u1.Y + matrix[1, 2] * u1.Z,
            matrix[2, 0] * u1.X + matrix[2, 1] * u1.Y + matrix[2, 2] * u1.Z
        );

        var v = LinFloat64Vector3D.Create(
            matrix[0, 0] * v1.X + matrix[0, 1] * v1.Y + matrix[0, 2] * v1.Z,
            matrix[1, 0] * v1.X + matrix[1, 1] * v1.Y + matrix[1, 2] * v1.Z,
            matrix[2, 0] * v1.X + matrix[2, 1] * v1.Y + matrix[2, 2] * v1.Z
        );

        var w = LinFloat64Vector3D.Create(
            matrix[0, 0] * w1.X + matrix[0, 1] * w1.Y + matrix[0, 2] * w1.Z,
            matrix[1, 0] * w1.X + matrix[1, 1] * w1.Y + matrix[1, 2] * w1.Z,
            matrix[2, 0] * w1.X + matrix[2, 1] * w1.Y + matrix[2, 2] * w1.Z
        );

        return new Triplet<LinFloat64Vector3D>(u, v, w);
    }


    private static double[] RotationMatrixToQuaternion(double[,] rotationMatrix)
    {
        var trace = rotationMatrix[0, 0] + rotationMatrix[1, 1] + rotationMatrix[2, 2];
        var q = new double[4];

        if (trace > 0)
        {
            var s = Math.Sqrt(trace + 1.0) * 2.0;
            q[0] = 0.25 * s;
            q[1] = (rotationMatrix[2, 1] - rotationMatrix[1, 2]) / s;
            q[2] = (rotationMatrix[0, 2] - rotationMatrix[2, 0]) / s;
            q[3] = (rotationMatrix[1, 0] - rotationMatrix[0, 1]) / s;
        }
        else if ((rotationMatrix[0, 0] > rotationMatrix[1, 1]) & (rotationMatrix[0, 0] > rotationMatrix[2, 2]))
        {
            var s = Math.Sqrt(1.0 + rotationMatrix[0, 0] - rotationMatrix[1, 1] - rotationMatrix[2, 2]) * 2.0;
            q[0] = (rotationMatrix[2, 1] - rotationMatrix[1, 2]) / s;
            q[1] = 0.25 * s;
            q[2] = (rotationMatrix[0, 1] + rotationMatrix[1, 0]) / s;
            q[3] = (rotationMatrix[0, 2] + rotationMatrix[2, 0]) / s;
        }
        else if (rotationMatrix[1, 1] > rotationMatrix[2, 2])
        {
            var s = Math.Sqrt(1.0 + rotationMatrix[1, 1] - rotationMatrix[0, 0] - rotationMatrix[2, 2]) * 2.0;
            q[0] = (rotationMatrix[0, 2] - rotationMatrix[2, 0]) / s;
            q[1] = (rotationMatrix[0, 1] + rotationMatrix[1, 0]) / s;
            q[2] = 0.25 * s;
            q[3] = (rotationMatrix[1, 2] + rotationMatrix[2, 1]) / s;
        }
        else
        {
            var s = Math.Sqrt(1.0 + rotationMatrix[2, 2] - rotationMatrix[0, 0] - rotationMatrix[1, 1]) * 2.0;
            q[0] = (rotationMatrix[1, 0] - rotationMatrix[0, 1]) / s;
            q[1] = (rotationMatrix[0, 2] + rotationMatrix[2, 0]) / s;
            q[2] = (rotationMatrix[1, 2] + rotationMatrix[2, 1]) / s;
            q[3] = 0.25 * s;
        }

        Normalize(q);
        return q;
    }

    private static double[,] QuaternionToRotationMatrix(double[] q)
    {
        double w = q[0], x = q[1], y = q[2], z = q[3];
        var rotationMatrix = new double[3, 3];

        rotationMatrix[0, 0] = 1 - 2 * (y * y + z * z);
        rotationMatrix[0, 1] = 2 * (x * y - z * w);
        rotationMatrix[0, 2] = 2 * (x * z + y * w);

        rotationMatrix[1, 0] = 2 * (x * y + z * w);
        rotationMatrix[1, 1] = 1 - 2 * (x * x + z * z);
        rotationMatrix[1, 2] = 2 * (y * z - x * w);

        rotationMatrix[2, 0] = 2 * (x * z - y * w);
        rotationMatrix[2, 1] = 2 * (y * z + x * w);
        rotationMatrix[2, 2] = 1 - 2 * (x * x + y * y);

        return rotationMatrix;
    }

    private static double[] Slerp(double[] q1, double[] q2, double t)
    {
        var dot = q1[0] * q2[0] + q1[1] * q2[1] + q1[2] * q2[2] + q1[3] * q2[3];
        var sign = dot < 0d ? -1d : 1d;

        // The angle between the two unit quaternions from the lengths of their difference and
        // sum, which is accurate for all angles
        var differenceNorm = 0d;
        var sumNorm = 0d;

        for (var i = 0; i < 4; i++)
        {
            var difference = sign * q2[i] - q1[i];
            var sum = sign * q2[i] + q1[i];

            differenceNorm += difference * difference;
            sumNorm += sum * sum;
        }

        var theta = 2d * Math.Atan2(Math.Sqrt(differenceNorm), Math.Sqrt(sumNorm));
        var sinTheta = Math.Sin(theta);

        // Below this angle linear interpolation is exact to rounding error
        var s0 = theta < 1e-8d ? 1d - t : Math.Sin((1d - t) * theta) / sinTheta;
        var s1 = sign * (theta < 1e-8d ? t : Math.Sin(t * theta) / sinTheta);

        var q = new double[4];
        for (var i = 0; i < 4; i++)
            q[i] = s0 * q1[i] + s1 * q2[i];

        Normalize(q);
        return q;
    }

    private static void Normalize(double[] q)
    {
        var norm =
            Math.Sqrt(
                q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]
            );

        for (var i = 0; i < 4; i++)
            q[i] /= norm;
    }
}