using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Reflection;

/// <summary>
/// Represents a vector reflection 3-D.
/// </summary>
public sealed class LinFloat64VectorReflection3D :
    ILinFloat64UnilinearMap3D
{
    /// <summary>
    /// Gets the reflection vector.
    /// </summary>
    public LinFloat64Vector3D ReflectionVector { get; }

    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 3;

    /// <summary>
    /// The map x ↦ 2(x·u)u − x is a 180° rotation about u in 3-D (determinant (−1)² = +1),
    /// so it never swaps handedness.
    /// </summary>
    public bool SwapsHandedness
        => false;


    /// <summary>
    /// Creates the reflection through the line spanned by <paramref name="vector"/>
    /// (the vector is normalized; it must be non-zero).
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorReflection3D(LinFloat64Vector3D vector)
    {
        if (vector.IsNearZero())
            throw new ArgumentException("The reflection vector must be non-zero.", nameof(vector));

        ReflectionVector = vector.ToUnitLinVector3D();
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return ReflectionVector.IsValid();
    }

    /// <summary>
    /// Determines whether this object is identity.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsIdentity()
    {
        return false;
    }

    /// <summary>
    /// Determines whether this object is nearly identity, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        return false;
    }

    /// <summary>
    /// Maps the basis vector.
    /// </summary>
    /// <param name="basisIndex">The basis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapBasisVector(int basisIndex)
    {
        Debug.Assert(basisIndex >= 0);

        var s = 2d * ReflectionVector[basisIndex];

        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(ReflectionVector, s)
            .SubtractTerm(basisIndex, 1d)
            .GetVector();
    }

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapVector(LinFloat64Vector3D vector)
    {
        var s = 2d * vector.VectorDot(ReflectionVector);

        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(ReflectionVector, s)
            .SubtractVector(vector)
            .GetVector();
    }

    /// <summary>
    /// Gets the vector reflection inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorReflection3D GetVectorReflectionInverse()
    {
        return this;
    }

    /// <summary>
    /// Gets the inverse map.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64UnilinearMap3D GetInverseMap()
    {
        return GetVectorReflectionInverse();
    }
}