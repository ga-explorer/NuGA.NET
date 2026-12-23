using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.Scalars;

// ReSharper disable CompareOfFloatsByEqualityOperator

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// Extension and helper methods for quaternion values.
/// </summary>
public static class LinFloat64QuaternionUtils
{
    /// <summary>
    /// Converts the given value to a quaternion.
    /// </summary>
    /// <param name="quaternion">The quaternion.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion ToQuaternion(this Quaternion quaternion)
    {
        return LinFloat64Quaternion.Create(
            quaternion.W, 
            -quaternion.X, 
            -quaternion.Y, 
            -quaternion.Z
        );
    }
    

    /// <summary>
    /// Determines whether the given value is nearly zero, within the given tolerance.
    /// </summary>
    /// <param name="quaternion">The quaternion.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearZero(this Quaternion quaternion, float tolerance = Float32Utils.DefaultTolerance)
    {
        return quaternion.X.IsNearZero(tolerance) &&
               quaternion.Y.IsNearZero(tolerance) &&
               quaternion.Z.IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether the given value is nearly normalized, within the given tolerance.
    /// </summary>
    /// <param name="quaternion">The quaternion.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearNormalized(this Quaternion quaternion, float tolerance = Float32Utils.DefaultTolerance)
    {
        return (quaternion.LengthSquared() - 1f).IsNearZero(tolerance);
    }

    /// <summary>
    /// Converts the given value to a system numerics quaternion.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quaternion ToSystemNumericsQuaternion(this ILinFloat64Vector3D vector)
    {
        return new Quaternion(
            (float)vector.X,
            (float)vector.Y,
            (float)vector.Z,
            0f
        );
    }

    /// <summary>
    /// Converts the given value to a system numerics quaternion.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quaternion ToSystemNumericsQuaternion(this ILinFloat64Vector3D vector, double scalar)
    {
        return new Quaternion(
            (float)vector.X,
            (float)vector.Y,
            (float)vector.Z,
            (float)scalar
        );
    }

    /// <summary>
    /// Gets the scalar part.
    /// </summary>
    /// <param name="quaternion">The quaternion.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetScalarPart(this Quaternion quaternion)
    {
        return quaternion.W;
    }

    /// <summary>
    /// Gets the vector part.
    /// </summary>
    /// <param name="quaternion">The quaternion.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D GetVectorPart(this Quaternion quaternion)
    {
        return LinFloat64Vector3D.Create(
            quaternion.X,
            quaternion.Y,
            quaternion.Z
        );
    }

    /// <summary>
    /// Gets the scalar vector parts.
    /// </summary>
    /// <param name="quaternion">The quaternion.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static (double, LinFloat64Vector3D) GetScalarVectorParts(this Quaternion quaternion)
    {
        return (
            quaternion.W,
            LinFloat64Vector3D.Create(quaternion.X, quaternion.Y, quaternion.Z)
        );
    }

    /// <summary>
    /// Computes the conjugate.
    /// </summary>
    /// <param name="quaternion">The quaternion.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quaternion Conjugate(this Quaternion quaternion)
    {
        return Quaternion.Conjugate(quaternion);
    }

    /// <summary>
    /// Inverts the value.
    /// </summary>
    /// <param name="quaternion">The quaternion.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quaternion Inverse(this Quaternion quaternion)
    {
        return Quaternion.Inverse(quaternion);
    }

    /// <summary>
    /// Normalizes the value.
    /// </summary>
    /// <param name="quaternion">The quaternion.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quaternion Normalize(this Quaternion quaternion)
    {
        return Quaternion.Normalize(quaternion);
    }

    /// <summary>
    /// Concatenates the value.
    /// </summary>
    /// <param name="quaternion1">The first quaternion.</param>
    /// <param name="quaternion2">The second quaternion.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quaternion Concatenate(this Quaternion quaternion1, Quaternion quaternion2)
    {
        return Quaternion.Concatenate(
            quaternion1,
            quaternion2
        );
    }

    /// <summary>
    /// Concatenates the value.
    /// </summary>
    /// <param name="quaternion1">The first quaternion.</param>
    /// <param name="quaternion2">The second quaternion.</param>
    /// <param name="quaternion3">The third quaternion.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quaternion Concatenate(this Quaternion quaternion1, Quaternion quaternion2, Quaternion quaternion3)
    {
        return Quaternion.Concatenate(
            Quaternion.Concatenate(
                quaternion1,
                quaternion2
            ),
            quaternion3
        );
    }

    /// <summary>
    /// Concatenates the value.
    /// </summary>
    /// <param name="quaternion1">The first quaternion.</param>
    /// <param name="quaternionList">The quaternion list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quaternion Concatenate(this Quaternion quaternion1, params Quaternion[] quaternionList)
    {
        return quaternionList.Aggregate(
            quaternion1,
            Quaternion.Concatenate
        );
    }

}