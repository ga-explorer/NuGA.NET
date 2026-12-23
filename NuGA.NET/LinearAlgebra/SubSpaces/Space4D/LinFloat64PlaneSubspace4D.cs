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
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace4D CreateFromVectors(ILinFloat64Vector4D vector1, ILinFloat64Vector4D vector2)
    {
        var u = vector1.ToUnitLinVector4D();

        // Two (near-)parallel vectors do not span a plane; without this check
        // the rejection below is 0/0 and silently produces NaN basis vectors
        if (vector2.IsNearParallelTo(u))
            throw new ArgumentException("The two spanning vectors are near-parallel and do not span a plane");

        var v = vector2.RejectOnUnitVector(u).ToUnitLinVector4D();

        return new LinFloat64PlaneSubspace4D(u, v);
    }

    /// <summary>
    /// Creates a plane subspace 4-D from unit vectors.
    /// </summary>
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace4D CreateFromUnitVectors(ILinFloat64Vector4D vector1, ILinFloat64Vector4D vector2)
    {
        return new LinFloat64PlaneSubspace4D(
            vector1.ToLinVector4D(),
            vector2.RejectOnUnitVector(vector1).ToUnitLinVector4D()
        );
    }

    /// <summary>
    /// Creates a plane subspace 4-D from orthogonal vectors.
    /// </summary>
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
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
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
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
    /// Determines whether near contains.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool NearContains(ILinFloat64Vector4D vector, double tolerance = 1E-12D)
    {
        if (vector.IsNearZero(tolerance))
            return true;

        // Project vector on subspace plane and compare with original vector

        var (xuDot, xvDot) = vector.VectorDot(BasisVector1, BasisVector2);

        var diffNorm = LinFloat64Vector4DUtils.L2NormSquared((vector - (xuDot * BasisVector1 + xvDot * BasisVector2)));

        return diffNorm < tolerance;

        //var rank = Matrix<double>.Build.DenseOfColumnArrays(
        //    vector,
        //    BasisVector1,
        //    BasisVector2
        //).Rank();

        //Debug.Assert(
        //    rank is 2 or 3
        //);

        //return rank == 2;
    }

    /// <summary>
    /// Determines whether near contains.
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
        throw new NotImplementedException();
    }
}