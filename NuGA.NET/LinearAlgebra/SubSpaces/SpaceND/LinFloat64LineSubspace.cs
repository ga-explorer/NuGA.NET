using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.SubSpaces.SpaceND;

/// <summary>
/// Represents a line subspace.
/// </summary>
public sealed class LinFloat64LineSubspace :
    ILinFloat64Subspace
{
    /// <summary>
    /// Creates a line subspace from vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64LineSubspace CreateFromVector(LinFloat64Vector vector)
    {
        return new LinFloat64LineSubspace(vector.ToUnitLinVector());
    }

    /// <summary>
    /// Creates a line subspace from unit vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64LineSubspace CreateFromUnitVector(LinFloat64Vector vector)
    {
        return new LinFloat64LineSubspace(vector);
    }


    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => BasisVector.VSpaceDimensions;

    /// <summary>
    /// Gets the subspace dimensions.
    /// </summary>
    public int SubspaceDimensions
        => 1;

    /// <summary>
    /// Gets the basis vector.
    /// </summary>
    public LinFloat64Vector BasisVector { get; }

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public IEnumerable<LinFloat64Vector> BasisVectors
    {
        get
        {
            yield return BasisVector;
        }
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64LineSubspace(LinFloat64Vector vector)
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
    public bool NearContains(LinFloat64Vector vector, double tolerance = 1E-12D)
    {
        // The distance of the vector from the line, relative to its length
        var rejection = vector - BasisVector * vector.ESp(BasisVector);

        return rejection.L2Norm() <= tolerance * Math.Max(1d, vector.L2Norm());
    }

    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="subspace">The subspace.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool NearContains(ILinFloat64Subspace subspace, double tolerance = Float64Utils.DefaultTolerance)
    {
        return subspace.SubspaceDimensions <= SubspaceDimensions &&
               subspace.BasisVectors.All(v => NearContains(v, tolerance));
    }

    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return BasisVector.IsValid() &&
               BasisVector.IsNearUnit();
    }

    /// <summary>
    /// Gets the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetVectorProjection(LinFloat64Vector vector)
    {
        return vector.ProjectOnUnitVector(BasisVector);
    }

    /// <summary>
    /// Gets the vector projection polar angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64PolarAngle GetVectorProjectionPolarAngle(LinFloat64Vector vector)
    {
        // Only two directions are possible on a line: along or against the basis vector
        return vector.ESp(BasisVector) >= 0d
            ? LinFloat64PolarAngle.Angle0
            : LinFloat64PolarAngle.Angle180;
    }

    /// <summary>
    /// Gets the vector rejection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetVectorRejection(LinFloat64Vector vector)
    {
        return vector.RejectOnUnitVector(BasisVector);
    }

}