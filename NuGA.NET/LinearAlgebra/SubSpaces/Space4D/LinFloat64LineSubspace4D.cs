using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.SubSpaces.Space4D;

/// <summary>
/// Represents a line subspace 4-D.
/// </summary>
public sealed class LinFloat64LineSubspace4D :
    ILinFloat64Subspace4D
{
    /// <summary>
    /// Creates a line subspace 4-D from vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64LineSubspace4D CreateFromVector(LinFloat64Vector4D vector)
    {
        return new LinFloat64LineSubspace4D(vector.ToUnitLinVector4D());
    }

    /// <summary>
    /// Creates a line subspace 4-D from unit vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64LineSubspace4D CreateFromUnitVector(LinFloat64Vector4D vector)
    {
        return new LinFloat64LineSubspace4D(vector);
    }


    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 4;

    /// <summary>
    /// Gets the subspace dimensions.
    /// </summary>
    public int SubspaceDimensions
        => 1;

    /// <summary>
    /// Gets the basis vector.
    /// </summary>
    public LinFloat64Vector4D BasisVector { get; }

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public IEnumerable<LinFloat64Vector4D> BasisVectors
    {
        get
        {
            yield return BasisVector;
        }
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64LineSubspace4D(LinFloat64Vector4D vector)
    {
        Debug.Assert(
            vector.IsNearUnit()
        );

        BasisVector = vector;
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
        // The distance of the vector from the line, relative to its length
        var v = vector.ToLinVector4D();
        var rejection = v - v.VectorDot(BasisVector) * BasisVector;

        return LinFloat64Vector4DUtils.L2Norm(rejection) <= tolerance * Math.Max(1d, LinFloat64Vector4DUtils.L2Norm(v));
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
        return subspace.SubspaceDimensions <= SubspaceDimensions &&
               subspace.BasisVectors.All(v => NearContains(v, tolerance));
    }

    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsValid()
    {
        return BasisVector.IsValid() && BasisVector.IsNearUnit();
    }
}