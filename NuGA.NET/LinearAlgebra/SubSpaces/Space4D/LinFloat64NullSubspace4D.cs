using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.SubSpaces.Space4D;

/// <summary>
/// Gets the i linear Float64 subspace 4-D.
/// </summary>
public readonly record struct LinFloat64NullSubspace4D :
    ILinFloat64Subspace4D
{
    /// <summary>
    /// Gets the instance.
    /// </summary>
    public static LinFloat64NullSubspace4D Instance { get; }
        = new LinFloat64NullSubspace4D();


    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 4;

    /// <summary>
    /// Gets the subspace dimensions.
    /// </summary>
    public int SubspaceDimensions
        => 0;

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public IEnumerable<LinFloat64Vector4D> BasisVectors
        => [];


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64NullSubspace4D"/> type.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64NullSubspace4D()
    {
    }


    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool NearContains(ILinFloat64Vector4D vector, double tolerance = 1E-12D)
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
    public bool NearContains(ILinFloat64Subspace4D subspace, double tolerance = Float64Utils.DefaultTolerance)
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
}