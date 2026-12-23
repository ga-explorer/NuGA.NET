using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.SubSpaces.Space3D;

/// <summary>
/// Gets the i linear Float64 subspace 3-D.
/// </summary>
public readonly record struct LinFloat64NullSubspace3D :
    ILinFloat64Subspace3D
{
    /// <summary>
    /// Gets the instance.
    /// </summary>
    public static LinFloat64NullSubspace3D Instance { get; }
        = new LinFloat64NullSubspace3D();


    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 3;

    /// <summary>
    /// Gets the subspace dimensions.
    /// </summary>
    public int SubspaceDimensions
        => 0;

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public IEnumerable<LinFloat64Vector3D> BasisVectors
        => [];


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64NullSubspace3D"/> type.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64NullSubspace3D()
    {
    }


    /// <summary>
    /// Gets the vector projection polar angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64PolarAngle GetVectorProjectionPolarAngle(LinFloat64Vector3D vector)
    {
        return LinFloat64PolarAngle.Angle0;
    }

    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool NearContains(LinFloat64Vector3D vector, double tolerance = 1E-12D)
    {
        return vector.L2Norm().IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="subspace">The subspace.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool NearContains(ILinFloat64Subspace3D subspace, double tolerance = Float64Utils.DefaultTolerance)
    {
        return subspace.SubspaceDimensions == 0;
    }

    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsValid()
    {
        return true;
    }

    /// <summary>
    /// Gets the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3D GetVectorProjection(LinFloat64Vector3D vector)
    {
        return LinFloat64Vector3D.Zero;
    }

    /// <summary>
    /// Gets the vector rejection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3D GetVectorRejection(LinFloat64Vector3D vector)
    {
        return vector;
    }

}