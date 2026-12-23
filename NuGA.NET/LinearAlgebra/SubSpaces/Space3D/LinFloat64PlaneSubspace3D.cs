using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.SubSpaces.Space3D;

/// <summary>
/// Represents a plane subspace 3-D.
/// </summary>
public sealed class LinFloat64PlaneSubspace3D :
    ILinFloat64Subspace3D
{
    /// <summary>
    /// Creates a plane subspace 3-D from vectors.
    /// </summary>
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace3D CreateFromVectors(ILinFloat64Vector3D vector1, ILinFloat64Vector3D vector2)
    {
        var u = vector1.ToUnitLinVector3D();

        // Two (near-)parallel vectors do not span a plane; without this check
        // the rejection below is 0/0 and silently produces NaN basis vectors
        if (vector2.IsNearParallelTo(u))
            throw new ArgumentException("The two spanning vectors are near-parallel and do not span a plane");

        var v = vector2.RejectOnUnitVector(u).ToUnitLinVector3D();

        return new LinFloat64PlaneSubspace3D(u, v);

    }

    /// <summary>
    /// Creates a plane subspace 3-D from unit vectors.
    /// </summary>
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace3D CreateFromUnitVectors(ILinFloat64Vector3D vector1, ILinFloat64Vector3D vector2)
    {
        return new LinFloat64PlaneSubspace3D(
            vector1.ToLinVector3D(),
            vector2.RejectOnUnitVector(vector1).ToUnitLinVector3D()
        );
    }

    /// <summary>
    /// Creates a plane subspace 3-D from orthogonal vectors.
    /// </summary>
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace3D CreateFromOrthogonalVectors(ILinFloat64Vector3D vector1, ILinFloat64Vector3D vector2)
    {
        return new LinFloat64PlaneSubspace3D(
            vector1.ToUnitLinVector3D(),
            vector2.ToUnitLinVector3D()
        );
    }

    /// <summary>
    /// Creates a plane subspace 3-D from orthonormal vectors.
    /// </summary>
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlaneSubspace3D CreateFromOrthonormalVectors(ILinFloat64Vector3D vector1, ILinFloat64Vector3D vector2)
    {
        return new LinFloat64PlaneSubspace3D(
            vector1.ToLinVector3D(),
            vector2.ToLinVector3D()
        );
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
        => 2;

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public IEnumerable<LinFloat64Vector3D> BasisVectors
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
    public LinFloat64Vector3D BasisVector1 { get; }

    /// <summary>
    /// Gets the basis vector 2.
    /// </summary>
    public LinFloat64Vector3D BasisVector2 { get; }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64PlaneSubspace3D(LinFloat64Vector3D vector1, LinFloat64Vector3D vector2)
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
    public bool NearContains(LinFloat64Vector3D vector, double tolerance = 1E-12D)
    {
        if (vector.IsNearZero(tolerance))
            return true;

        // Project vector on subspace plane and compare with original vector

        var (xuDot, xvDot) = vector.VectorDot(BasisVector1, BasisVector2);

        var diffNorm = LinFloat64Vector3DUtils.L2NormSquared((vector - (xuDot * BasisVector1 + xvDot * BasisVector2)));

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
    /// Gets the vector projection polar angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle GetVectorProjectionPolarAngle(LinFloat64Vector3D vector)
    {
        var (u1Dot, u2Dot) =
            vector.VectorDot(BasisVector1, BasisVector2);

        return LinFloat64PolarAngle.FromVector(u1Dot, u2Dot);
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