using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.SubSpaces.Space3D;

/// <summary>
/// Represents a line subspace 3-D.
/// </summary>
public sealed class LinFloat64LineSubspace3D :
    ILinFloat64Subspace3D
{
    /// <summary>
    /// Creates a line subspace 3-D from vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64LineSubspace3D CreateFromVector(LinFloat64Vector3D vector)
    {
        var length =
            LinFloat64Vector3DUtils.L2Norm(vector);

        var unitVector =
            length.IsNearOne() ? vector : vector / length;

        return new LinFloat64LineSubspace3D(unitVector);
    }

    /// <summary>
    /// Creates a line subspace 3-D from unit vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64LineSubspace3D CreateFromUnitVector(LinFloat64Vector3D vector)
    {
        return new LinFloat64LineSubspace3D(vector);
    }


    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 3;

    /// <summary>
    /// Gets the subspace dimensions.
    /// </summary>
    public int SubspaceDimensions
        => 1;

    /// <summary>
    /// Gets the basis vector.
    /// </summary>
    public LinFloat64Vector3D BasisVector { get; }

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public IEnumerable<LinFloat64Vector3D> BasisVectors
    {
        get
        {
            yield return BasisVector;
        }
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64LineSubspace3D(LinFloat64Vector3D vector)
    {
        Debug.Assert(
            vector.IsNearUnit()
        );

        BasisVector = vector;
    }


    /// <summary>
    /// Gets the vector projection polar angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64PolarAngle GetVectorProjectionPolarAngle(LinFloat64Vector3D vector)
    {
        throw new NotImplementedException();
    }

    /// <summary>
    /// Determines whether near contains.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool NearContains(LinFloat64Vector3D vector, double tolerance = 1E-12D)
    {
        return vector.IsNearZero(tolerance) ||
               vector.IsNearParallelToUnit(BasisVector, tolerance);
    }

    /// <summary>
    /// Determines whether near contains.
    /// </summary>
    /// <param name="subspace">The subspace.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool NearContains(ILinFloat64Subspace3D subspace, double tolerance = Float64Utils.DefaultTolerance)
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
        throw new NotImplementedException();
    }

    /// <summary>
    /// Gets the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3D GetVectorProjection(LinFloat64Vector3D vector)
    {
        throw new NotImplementedException();
    }

    /// <summary>
    /// Gets the vector rejection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3D GetVectorRejection(LinFloat64Vector3D vector)
    {
        throw new NotImplementedException();
    }

}