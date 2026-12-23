using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.SubSpaces.SpaceND;

/// <summary>
/// Represents a plane subspace.
/// </summary>
public sealed class LinFloat64PlaneSubspace :
    ILinFloat64Subspace
{
    /// <summary>
    /// Creates a plane subspace from spanning vectors.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace CreateFromSpanningVectors(LinFloat64Vector vector1, LinFloat64Vector vector2)
    {
        var u = vector1.ToUnitLinVector();

        // The direction left after the rejection must be well above rounding errors, otherwise it is noise
        var w = vector2.ToUnitLinVector().RejectOnUnitVector(u);
        if (!(w.L2Norm() > 16d * Float64Utils.MachineEpsilon))
            throw new ArgumentException("The two spanning vectors are parallel and do not span a plane");

        var v = w.ToUnitLinVector().RejectOnUnitVector(u).DivideByENorm();

        return new LinFloat64PlaneSubspace(u, v);
    }

    /// <summary>
    /// Creates a plane subspace from unit vectors.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace CreateFromUnitVectors(LinFloat64Vector vector1, LinFloat64Vector vector2)
    {
        // The direction left after the rejection must be well above rounding errors, otherwise it is noise
        var w = vector2.ToUnitLinVector().RejectOnUnitVector(vector1);
        if (!(w.L2Norm() > 16d * Float64Utils.MachineEpsilon))
            throw new ArgumentException("The two spanning vectors are parallel and do not span a plane");

        return new LinFloat64PlaneSubspace(
            vector1,
            w.ToUnitLinVector().RejectOnUnitVector(vector1).DivideByENorm()
        );
    }

    /// <summary>
    /// Creates a plane subspace from orthogonal vectors.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace CreateFromOrthogonalVectors(LinFloat64Vector vector1, LinFloat64Vector vector2)
    {
        return new LinFloat64PlaneSubspace(
            vector1.ToUnitLinVector(),
            vector2.ToUnitLinVector()
        );
    }

    /// <summary>
    /// Creates a plane subspace from orthonormal vectors.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace CreateFromOrthonormalVectors(LinFloat64Vector vector1, LinFloat64Vector vector2)
    {
        return new LinFloat64PlaneSubspace(
            vector1,
            vector2
        );
    }


    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => Math.Max(BasisVector1.VSpaceDimensions, BasisVector2.VSpaceDimensions);

    /// <summary>
    /// Gets the subspace dimensions.
    /// </summary>
    public int SubspaceDimensions
        => 2;

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public IEnumerable<LinFloat64Vector> BasisVectors
    {
        get
        {
            yield return BasisVector1;
            yield return BasisVector2;
        }
    }

    /// <summary>
    /// Gets the basis vector 1.
    /// </summary>
    public LinFloat64Vector BasisVector1 { get; }

    /// <summary>
    /// Gets the basis vector 2.
    /// </summary>
    public LinFloat64Vector BasisVector2 { get; }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64PlaneSubspace(LinFloat64Vector vector1, LinFloat64Vector vector2)
    {
        BasisVector1 = vector1;
        BasisVector2 = vector2;

        Debug.Assert(IsValid());
    }


    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool NearContains(LinFloat64Vector vector, double tolerance = 1E-12D)
    {
        // The distance of the vector from the plane, relative to its length
        return GetVectorRejection(vector).L2Norm() <= tolerance * Math.Max(1d, vector.L2Norm());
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
        return BasisVector1.IsValid() &&
               BasisVector2.IsValid() &&
               BasisVector1.IsNearOrthonormalWith(BasisVector2);
    }

    /// <summary>
    /// Gets the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetVectorProjection(LinFloat64Vector vector)
    {
        var (u1Dot, u2Dot) =
            vector.VectorDot(BasisVector1, BasisVector2);

        return LinFloat64VectorComposer
            .Create()
            .SetVector(BasisVector1, u1Dot)
            .AddVector(BasisVector2, u2Dot)
            .GetLinVector();
    }

    /// <summary>
    /// Gets the vector projection polar angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle GetVectorProjectionPolarAngle(LinFloat64Vector vector)
    {
        return LinFloat64PolarAngle.FromVector(
            vector.VectorDot(BasisVector1, BasisVector2)
        );
    }

    /// <summary>
    /// Gets the vector rejection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetVectorRejection(LinFloat64Vector vector)
    {
        var (u1Dot, u2Dot) =
            vector.VectorDot(BasisVector1, BasisVector2);

        return LinFloat64VectorComposer
            .Create()
            .SetVector(vector)
            .AddVector(BasisVector1, -u1Dot)
            .AddVector(BasisVector2, -u2Dot)
            .GetLinVector();
    }
}