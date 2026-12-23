using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.SubSpaces.Space4D;

/// <summary>
/// Represents a plane subspace 4-D.
/// </summary>
public sealed class LinFloat64PlaneSubspace4D :
    ILinFloat64Subspace4D
{
    /// <summary>
    /// Creates a plane subspace 4-D from vectors.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace4D CreateFromVectors(ILinFloat64Vector4D vector1, ILinFloat64Vector4D vector2)
    {
        var u = vector1.ToUnitLinVector4D();

        // The direction left after the rejection must be well above rounding errors, otherwise it is noise
        var w = vector2.ToUnitLinVector4D().RejectOnUnitVector(u);
        if (!(w.L2Norm() > 16d * Float64Utils.MachineEpsilon))
            throw new ArgumentException("The two spanning vectors are parallel and do not span a plane");

        var v = w.ToUnitLinVector4D().RejectOnUnitVector(u).ToUnitLinVector4D();

        return new LinFloat64PlaneSubspace4D(u, v);
    }

    /// <summary>
    /// Creates a plane subspace 4-D from unit vectors.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace4D CreateFromUnitVectors(ILinFloat64Vector4D vector1, ILinFloat64Vector4D vector2)
    {
        // The direction left after the rejection must be well above rounding errors, otherwise it is noise
        var w = vector2.ToUnitLinVector4D().RejectOnUnitVector(vector1);
        if (!(w.L2Norm() > 16d * Float64Utils.MachineEpsilon))
            throw new ArgumentException("The two spanning vectors are parallel and do not span a plane");

        return new LinFloat64PlaneSubspace4D(
            vector1.ToLinVector4D(),
            w.ToUnitLinVector4D().RejectOnUnitVector(vector1).ToUnitLinVector4D()
        );
    }

    /// <summary>
    /// Creates a plane subspace 4-D from orthogonal vectors.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace4D CreateFromOrthogonalVectors(ILinFloat64Vector4D vector1, ILinFloat64Vector4D vector2)
    {
        return new LinFloat64PlaneSubspace4D(
            vector1.ToUnitLinVector4D(),
            vector2.ToUnitLinVector4D()
        );
    }

    /// <summary>
    /// Creates a plane subspace 4-D from orthonormal vectors.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace4D CreateFromOrthonormalVectors(ILinFloat64Vector4D vector1, ILinFloat64Vector4D vector2)
    {
        return new LinFloat64PlaneSubspace4D(
            vector1.ToLinVector4D(),
            vector2.ToLinVector4D()
        );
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
        => 2;

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public IEnumerable<LinFloat64Vector4D> BasisVectors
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
    public LinFloat64Vector4D BasisVector1 { get; }

    /// <summary>
    /// Gets the basis vector 2.
    /// </summary>
    public LinFloat64Vector4D BasisVector2 { get; }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64PlaneSubspace4D(LinFloat64Vector4D vector1, LinFloat64Vector4D vector2)
    {
        Debug.Assert(
            vector1.IsNearOrthonormalWith(vector2)
        );

        BasisVector1 = vector1;
        BasisVector2 = vector2;
    }


    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool NearContains(ILinFloat64Vector4D vector, double tolerance = 1E-12D)
    {
        // The distance of the vector from the plane, relative to its length
        var v = vector.ToLinVector4D();
        var (xuDot, xvDot) = v.VectorDot(BasisVector1, BasisVector2);
        var rejection = v - (xuDot * BasisVector1 + xvDot * BasisVector2);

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
        return BasisVector1.IsValid() &&
               BasisVector2.IsValid() &&
               BasisVector1.IsNearOrthonormalWith(BasisVector2);
    }
}