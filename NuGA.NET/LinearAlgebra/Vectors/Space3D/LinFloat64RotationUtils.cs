using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D
{
    /// <summary>
    /// Extension and helper methods for rotation values.
    /// </summary>
    public static class LinFloat64RotationUtils
    {
        
        /// <summary>
        /// Create a rotation quaternion given an axis and angle of rotation
        /// </summary>
        /// <param name="axis">The axis.</param>
        /// <param name="angle">The angle.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64Quaternion RotationAxisAngleToQuaternion(this ILinFloat64Vector3D axis, ILinFloat64Angle angle)
        {
            return LinFloat64Quaternion.CreateFromAxisAngle(axis, angle);
        }


        /// <summary>
        /// Create a rotation quaternion given a vector of rotation.
        /// The length of the vector encodes the angle of rotation as (length * 2 PI).
        /// The normalized vector direction encodes the axis of rotation.
        /// </summary>
        /// <param name="vector">The vector.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64Quaternion RotationVectorToQuaternion(this ILinFloat64Vector3D vector)
        {
            var (length, unitVector) =
                vector.ToLengthAndUnitDirection();

            return LinFloat64Quaternion.CreateFromAxisAngle(
                unitVector,
                (length * Math.Tau).RadiansToPolarAngle()
            );
        }


        /// <summary>
        /// Create a rotation quaternion given a rotation matrix.
        /// TODO: Validate this
        /// </summary>
        /// <param name="matrix">The rotation matrix.</param>
        /// <returns>The newly created quaternion.</returns>
        public static LinFloat64Quaternion RotationMatrixToQuaternion(this Matrix4x4 matrix)
        {
            return LinFloat64Quaternion.CreateFromRotationMatrix(matrix);
        }


        /// <summary>
        /// Create a rotation quaternion given yaw, pitch, and roll.
        /// https://en.wikipedia.org/wiki/Aircraft_principal_axes
        /// TODO: Validate this
        /// </summary>
        /// <param name="yaw">The yaw angle, in radians, around the Y axis.</param>
        /// <param name="pitch">The pitch angle, in radians, around the X axis.</param>
        /// <param name="roll">The roll angle, in radians, around the Z axis.</param>
        /// <returns>The resulting quaternion.</returns>
        public static LinFloat64Quaternion YawPitchRollToQuaternion(this double yaw, double pitch, double roll)
        {
            return LinFloat64Quaternion.CreateFromYawPitchRoll(yaw, pitch, roll);
        }
        

        /// <summary>
        /// Converts the vector to vector rotation vector.
        /// </summary>
        /// <param name="srcVector">The src vector.</param>
        /// <param name="dstVector">The dst vector.</param>
        /// <returns>The result.</returns>
        public static LinFloat64Vector3D VectorToVectorRotationVector(this ILinFloat64Vector3D srcVector, ILinFloat64Vector3D dstVector)
        {
            var (u, a) =
                srcVector.VectorToVectorRotationAxisAngle(dstVector);

            return u.VectorTimes(a.RadiansValue / Math.Tau);
        }


        /// <summary>
        /// Converts the vector to vector rotation axis angle.
        /// </summary>
        /// <param name="srcVector">The src vector.</param>
        /// <param name="dstVector">The dst vector.</param>
        /// <returns>The result.</returns>
        public static (LinFloat64Vector3D, LinFloat64PolarAngle) VectorToVectorRotationAxisAngle(this ILinFloat64Vector3D srcVector, ILinFloat64Vector3D dstVector)
        {
            var u = srcVector.ToUnitLinVector3D();
            var v = dstVector.ToUnitLinVector3D();

            // The part of the target vector normal to the source vector. The difference (or the sum) of
            // the vectors keeps the digits that identify the plane of nearly equal (or opposite) vectors
            var angleCos = u.VectorDot(v);
            var normal = angleCos >= 0d ? v - u : v + u;

            normal -= normal.VectorDot(u) * u;

            var norm = normal.L2Norm();

            // The plane of rotation is arbitrary for equal and opposite vectors
            if (norm == 0d)
                return (
                    u.GetUnitNormal(),
                    angleCos >= 0d ? LinFloat64PolarAngle.Angle0 : LinFloat64PolarAngle.Angle180
                );

            normal = normal / norm;
            normal = (normal - normal.VectorDot(u) * u).ToUnitLinVector3D();

            return (
                u.VectorUnitCross(normal),
                LinFloat64PolarAngle.FromVector(angleCos, Math.Max(0d, v.VectorDot(normal)))
            );
        }
        
        /// <summary>
        /// Create a rotation axis and angle given a vector and its rotated version.
        /// The returned axis is parallel to the given axis of rotation
        /// </summary>
        /// <param name="srcVector">The src vector.</param>
        /// <param name="dstVector">The dst vector.</param>
        /// <param name="rotationAxis">The rotation axis.</param>
        /// <returns>The result.</returns>
        /// <exception cref="InvalidOperationException"></exception>
        public static (LinFloat64Vector3D, ILinFloat64Angle) VectorToVectorRotationAxisAngle(this ILinFloat64Vector3D srcVector, LinBasisVector dstVector, LinBasisVector rotationAxis)
        {
            return srcVector.VectorToVectorRotationAxisAngle(
                dstVector.ToLinVector3D(),
                rotationAxis.ToLinVector3D()
            );
        }

        /// <summary>
        /// Create a rotation axis and angle given a vector and its rotated version.
        /// The returned axis is parallel to the given axis of rotation
        /// </summary>
        /// <param name="srcVector">The src vector.</param>
        /// <param name="dstVector">The dst vector.</param>
        /// <param name="rotationAxis">The rotation axis.</param>
        /// <returns>The result.</returns>
        /// <exception cref="InvalidOperationException"></exception>
        public static (LinFloat64Vector3D, ILinFloat64Angle) VectorToVectorRotationAxisAngle(this ILinFloat64Vector3D srcVector, ILinFloat64Vector3D dstVector, ILinFloat64Vector3D rotationAxis)
        {
            if (rotationAxis.IsNearZero())
                return VectorToVectorRotationAxisAngle(srcVector, dstVector);

            var cosAngle1 = srcVector.GetAngleCos(rotationAxis);
            var cosAngle2 = dstVector.GetAngleCos(rotationAxis);

            if (!cosAngle1.IsNearEqual(cosAngle2))
                throw new InvalidOperationException();

            // The signed angle about the given axis between the parts of the vectors normal to it
            var axis = rotationAxis.ToUnitLinVector3D();
            var v1 = srcVector.ToUnitLinVector3D();
            var v2 = dstVector.ToUnitLinVector3D();

            v1 -= v1.VectorDot(axis) * axis;
            v2 -= v2.VectorDot(axis) * axis;

            var angleCos = v1.VectorDot(v2);
            var angleSin = v1.VectorCross(v2).VectorDot(axis);

            return (
                axis,
                angleCos == 0d && angleSin == 0d
                    ? LinFloat64PolarAngle.Angle0
                    : LinFloat64PolarAngle.FromVector(angleCos, angleSin)
            );
        }
        

        /// <summary>
        /// https://stackoverflow.com/questions/1171849/finding-quaternion-representing-the-rotation-from-one-vector-to-another
        /// https://math.stackexchange.com/questions/4520571/how-to-get-a-rotation-quaternion-from-two-vectors
        /// https://math.stackexchange.com/questions/180418/calculate-rotation-matrix-to-align-vector-a-to-vector-b-in-3d
        /// </summary>
        /// <param name="srcVector">The src vector.</param>
        /// <param name="dstVector">The dst vector.</param>
        /// <param name="tolerance">The tolerance.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64Quaternion VectorToVectorRotationQuaternion(this ILinFloat64Vector3D srcVector, ILinFloat64Vector3D dstVector, double tolerance = Float64Utils.DefaultTolerance)
        {
            var (axis, angle) = srcVector.VectorToVectorRotationAxisAngle(dstVector);

            return LinFloat64Quaternion.CreateFromAxisAngle(axis, angle);
        }
        
        /// <summary>
        /// Converts the vector to vector rotation quaternion.
        /// </summary>
        /// <param name="srcVector">The src vector.</param>
        /// <param name="dstVector">The dst vector.</param>
        /// <param name="rotationAxis">The rotation axis.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64Quaternion VectorToVectorRotationQuaternion(this ILinFloat64Vector3D srcVector, LinBasisVector dstVector, LinBasisVector rotationAxis)
        {
            var (u, a) =
                srcVector.VectorToVectorRotationAxisAngle(dstVector, rotationAxis);

            return u.RotationAxisAngleToQuaternion(a);
        }

        /// <summary>
        /// Converts the vector to vector rotation quaternion.
        /// </summary>
        /// <param name="srcVector">The src vector.</param>
        /// <param name="dstVector">The dst vector.</param>
        /// <param name="rotationAxis">The rotation axis.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64Quaternion VectorToVectorRotationQuaternion(this ILinFloat64Vector3D srcVector, ILinFloat64Vector3D dstVector, ILinFloat64Vector3D rotationAxis)
        {
            var (u, a) =
                srcVector.VectorToVectorRotationAxisAngle(dstVector, rotationAxis);

            return u.RotationAxisAngleToQuaternion(a);
        }

        /// <summary>
        /// Converts the nearest basis to vector rotation quaternion.
        /// </summary>
        /// <param name="dstVector">The dst vector.</param>
        /// <returns>The result.</returns>
        public static (LinBasisVector, LinFloat64Quaternion) NearestBasisToVectorRotationQuaternion(this ILinFloat64Vector3D dstVector)
        {
            var axis = dstVector.SelectNearestBasisVector();
            var u = axis.ToLinVector3D();
            var v = dstVector.ToUnitLinVector3D();

            // The half-angle quaternion (1 + u·v, -u × v), normalized. The nearest basis vector has
            // u·v > 0, so there is no cancellation. The minus sign is the convention of this class,
            // as in LinFloat64Quaternion.CreateFromAxisAngle.
            var cross = u.VectorCross(v);

            var quaternion = LinFloat64Quaternion.Create(
                1d + u.VectorDot(v),
                -cross.X,
                -cross.Y,
                -cross.Z
            ).Normalize();

            return (axis, quaternion);
        }

        /// <summary>
        /// Converts the vector to vector rotation quaternion.
        /// </summary>
        /// <param name="srcVector">The src vector.</param>
        /// <param name="dstVector">The dst vector.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64Quaternion VectorToVectorRotationQuaternion(this ILinFloat64Vector3D srcVector, LinBasisVector dstVector)
        {
            return srcVector.VectorToVectorRotationQuaternion(dstVector.ToLinVector3D());
        }

        

        /// <summary>
        /// Rotates the vector using axis angle.
        /// </summary>
        /// <param name="vector">The vector.</param>
        /// <param name="axis">The axis.</param>
        /// <param name="angle">The angle.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64Vector3D RotateVectorUsingAxisAngle(this ILinFloat64Vector3D vector, ILinFloat64Vector3D axis, ILinFloat64Angle angle)
        {
            var quaternion = LinFloat64Quaternion.CreateFromAxisAngle(axis, angle);

            return quaternion.RotateVector(vector);
        }
        
        /// <summary>
        /// Rotates the vector using vector.
        /// </summary>
        /// <param name="vector">The vector.</param>
        /// <param name="rotationVector">The rotation vector.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64Vector3D RotateVectorUsingVector(this ILinFloat64Vector3D vector, ILinFloat64Vector3D rotationVector)
        {
            return rotationVector
                .RotationVectorToQuaternion()
                .RotateVector(vector);
        }

        /// <summary>
        /// Rotates the vector using quaternion.
        /// </summary>
        /// <param name="vector">The vector.</param>
        /// <param name="quaternion">The quaternion.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64Vector3D RotateVectorUsingQuaternion(this ILinFloat64Vector3D vector, Quaternion quaternion)
        {
            return quaternion.ToQuaternion().RotateVector(vector);
        }
        
        /// <summary>
        /// Rotates the vector using quaternion.
        /// </summary>
        /// <param name="vector">The vector.</param>
        /// <param name="quaternion">The quaternion.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64Vector3D RotateVectorUsingQuaternion(this ILinFloat64Vector3D vector, LinFloat64Quaternion quaternion)
        {
            return quaternion.RotateVector(vector);
        }


        /// <summary>
        /// Rotates the vector.
        /// </summary>
        /// <param name="quaternion">The quaternion.</param>
        /// <param name="vector">The vector.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64Vector3D RotateVector(this Quaternion quaternion, LinBasisVector vector)
        {
            return quaternion.ToQuaternion().RotateVector(vector);
        }

        /// <summary>
        /// Rotates the vector.
        /// </summary>
        /// <param name="quaternion">The quaternion.</param>
        /// <param name="x">The x component.</param>
        /// <param name="y">The y component.</param>
        /// <param name="z">The z component.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64Vector3D RotateVector(this Quaternion quaternion, double x, double y, double z)
        {
            return quaternion.ToQuaternion().RotateVector(
                LinFloat64Vector3D.Create(x, y, z)
            );
        }

        /// <summary>
        /// Rotates the vector.
        /// </summary>
        /// <param name="quaternion">The quaternion.</param>
        /// <param name="vector">The vector.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static LinFloat64Vector3D RotateVector(this Quaternion quaternion, ILinFloat64Vector3D vector)
        {
            return quaternion.ToQuaternion().RotateVector(vector);
        }


        /// <summary>
        /// Spherical Linear Interpolation of two normalized quaternions.
        /// See https://en.wikipedia.org/wiki/Slerp for details
        /// </summary>
        /// <param name="v1">The first vector.</param>
        /// <param name="v2">The second vector.</param>
        /// <param name="t">The interpolation parameter in [0, 1].</param>
        /// <param name="tolerance">The tolerance below which linear interpolation is used.</param>
        /// <returns>The result.</returns>
        public static LinFloat64Quaternion Slerp(this double t, LinFloat64Quaternion v1, LinFloat64Quaternion v2, double tolerance = Float64Utils.DefaultTolerance)
        {
            return v1.Slerp(v2, t, tolerance);
        }

        /// <summary>
        /// Spherically interpolates the value.
        /// </summary>
        /// <param name="tList">The t list.</param>
        /// <param name="v1">The first vector.</param>
        /// <param name="v2">The second vector.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static IEnumerable<LinFloat64Quaternion> Slerp(this IEnumerable<double> tList, LinFloat64Quaternion v1, LinFloat64Quaternion v2)
        {
            return tList.Select(t => t.Slerp(v1, v2));
        }

    }
}
