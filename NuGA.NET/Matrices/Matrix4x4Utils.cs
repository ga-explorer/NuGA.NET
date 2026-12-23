using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;

// ReSharper disable InconsistentNaming

namespace NuGA.NET.Matrices
{
    public static class Matrix4x4Utils
    {
        // ------------------------------------------------------------------
        // Existing translation factory (uses Matrix4x4.CreateTranslation)
        // ------------------------------------------------------------------
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineTranslation3D(float x, float y, float z)
        {
            return Matrix4x4.CreateTranslation(x, y, z);
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineTranslation3D(Vector3 translation)
        {
            return Matrix4x4.CreateTranslation(translation);
        }

        // ------------------------------------------------------------------
        // Scaling factories (use Matrix4x4.CreateScale)
        // ------------------------------------------------------------------
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineScaling3D(float sx, float sy, float sz)
        {
            return Matrix4x4.CreateScale(sx, sy, sz);
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineScaling3D(float s)
        {
            return Matrix4x4.CreateScale(s);
        }

        // ------------------------------------------------------------------
        // Rotation about principal axes
        // ------------------------------------------------------------------
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineXRotation3D(float angleRadians)
        {
            return Matrix4x4.CreateRotationX(angleRadians);
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineYRotation3D(float angleRadians)
        {
            return Matrix4x4.CreateRotationY(angleRadians);
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineZRotation3D(float angleRadians)
        {
            return Matrix4x4.CreateRotationZ(angleRadians);
        }

        // ------------------------------------------------------------------
        // Rotation from quaternion (use Matrix4x4.CreateFromQuaternion)
        // ------------------------------------------------------------------
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineRotation3D(Quaternion quaternion)
        {
            return Matrix4x4.CreateFromQuaternion(quaternion);
        }

        // ------------------------------------------------------------------
        // Rotation from axis + angle (use Matrix4x4.CreateFromAxisAngle)
        // ------------------------------------------------------------------
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineRotation3D(Vector3 axis, float angleRadians)
        {
            return Matrix4x4.CreateFromAxisAngle(axis, angleRadians);
        }

        // ------------------------------------------------------------------
        // Rotation that maps one unit vector to another (manual construction)
        // ------------------------------------------------------------------
        public static Matrix4x4 AffineRotation3D(Vector3 srcUnitVector, Vector3 dstUnitVector)
        {
            // Evaluated in double precision, then rounded once. Matrix4x4 multiplies row vectors,
            // so its entries are those of the transposed column-vector matrix.
            var m = SquareMatrix3.CreateVectorToVectorRotationMatrix3D(
                LinFloat64Vector3D.Create(srcUnitVector.X, srcUnitVector.Y, srcUnitVector.Z),
                LinFloat64Vector3D.Create(dstUnitVector.X, dstUnitVector.Y, dstUnitVector.Z)
            );

            return new Matrix4x4(
                (float)m.Scalar00, (float)m.Scalar10, (float)m.Scalar20, 0f,
                (float)m.Scalar01, (float)m.Scalar11, (float)m.Scalar21, 0f,
                (float)m.Scalar02, (float)m.Scalar12, (float)m.Scalar22, 0f,
                0f, 0f, 0f, 1f
            );
        }

        // ------------------------------------------------------------------
        // Reflection matrices (manual construction)
        // ------------------------------------------------------------------
        
        // reflect across XY plane (z → -z)
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineXyReflection3D() 
        {
            return new Matrix4x4(
                1f, 0f, 0f, 0f,
                0f, 1f, 0f, 0f,
                0f, 0f, -1f, 0f,
                0f, 0f, 0f, 1f
            );
        }

        // reflect across YZ plane (x → -x)
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineYzReflection3D() 
        {
            return new Matrix4x4(
                -1f, 0f, 0f, 0f,
                0f, 1f, 0f, 0f,
                0f, 0f, 1f, 0f,
                0f, 0f, 0f, 1f
            );
        }

        // reflect across ZX plane (y → -y)
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineZxReflection3D() 
        {
            return new Matrix4x4(
                1f, 0f, 0f, 0f,
                0f, -1f, 0f, 0f,
                0f, 0f, 1f, 0f,
                0f, 0f, 0f, 1f
            );
        }

        // reflect through X-axis (y,z → -y,-z)
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 CreateXReflectionMatrix3D() 
        {
            return new Matrix4x4(
                1f, 0f, 0f, 0f,
                0f, -1f, 0f, 0f,
                0f, 0f, -1f, 0f,
                0f, 0f, 0f, 1f
            );
        }

        // reflect through Y-axis (x,z → -x,-z)
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineYReflection3D() 
        {
            return new Matrix4x4(
                -1f, 0f, 0f, 0f,
                0f, 1f, 0f, 0f,
                0f, 0f, -1f, 0f,
                0f, 0f, 0f, 1f
            );
        }

        // reflect through Z-axis (x,y → -x,-y)
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineZReflection3D() 
        {
            return new Matrix4x4(
                -1f, 0f, 0f, 0f,
                0f, -1f, 0f, 0f,
                0f, 0f, 1f, 0f,
                0f, 0f, 0f, 1f
            );
        }

        // point reflection through origin
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineOriginReflection3D() 
        {
            return new Matrix4x4(
                -1f, 0f, 0f, 0f,
                0f, -1f, 0f, 0f,
                0f, 0f, -1f, 0f,
                0f, 0f, 0f, 1f
            );
        }

        // ------------------------------------------------------------------
        // Affine matrix from columns (manual construction)
        // ------------------------------------------------------------------
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineFromRows3D(Vector3 c1, Vector3 c2, Vector3 c3)
        {
            return new Matrix4x4(
                c1.X, c1.Y, c1.Z, 0f,
                c2.X, c2.Y, c2.Z, 0f,
                c3.X, c3.Y, c3.Z, 0f,
                0f, 0f, 0f, 1f
            );
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 AffineFromRows3D(Vector3 c1, Vector3 c2, Vector3 c3, Vector3 c4)
        {
            return new Matrix4x4(
                c1.X, c1.Y, c1.Z, 0f,
                c2.X, c2.Y, c2.Z, 0f,
                c3.X, c3.Y, c3.Z, 0f,
                c4.X, c4.Y, c4.Z, 1f
            );
        }


        // ------------------------------------------------------------------
        // Identity and Zero (Zero is the default Matrix4x4)
        // ------------------------------------------------------------------
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 Identity() => Matrix4x4.Identity;

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Matrix4x4 Zero() => new Matrix4x4();
    }
}