using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Frames.Space3D;

/// <summary>
/// This class represents a directions frame of 3 vectors U, V, W where
/// the components are double precision numbers
/// </summary>
public class LinFloat64AffineFrame3D :
    ILinFloat64Vector3D
{
    /// <summary>
    /// Create a set of 3 right-handed orthonormal direction vectors from the given vector
    /// </summary>
    /// <param name="origin">The origin.</param>
    /// <param name="direction">The direction.</param>
    /// <param name="rightHanded">The right handed.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64AffineFrame3D CreateOrthonormal(ILinFloat64Vector3D origin, ILinFloat64Vector3D direction, bool rightHanded = true)
    {
        Debug.Assert(!direction.L2NormSquared().IsNearZero());

        var u = direction.ToUnitLinVector3D();
        var v = direction.GetUnitNormal();
        var w = rightHanded ? u.VectorUnitCross(v) : v.VectorUnitCross(u);

        return new LinFloat64AffineFrame3D(
            origin.ToLinVector3D(),
            u,
            v,
            w
        );
    }

    /// <summary>
    /// Creates an affine frame 3-D.
    /// </summary>
    /// <param name="origin">The origin.</param>
    /// <param name="direction1">The first direction.</param>
    /// <param name="direction2">The second direction.</param>
    /// <param name="direction3">The third direction.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64AffineFrame3D Create(ILinFloat64Vector3D origin, ILinFloat64Vector3D direction1, ILinFloat64Vector3D direction2, ILinFloat64Vector3D direction3)
    {
        Debug.Assert(!direction1.L2NormSquared().IsNearZero());

        return new LinFloat64AffineFrame3D(
            origin.ToLinVector3D(),
            direction1.ToLinVector3D(),
            direction2.ToLinVector3D(),
            direction3.ToLinVector3D()
        );
    }


    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 3;

    /// <summary>
    /// Gets the first item.
    /// </summary>
    public double Item1
        => Origin.X;

    /// <summary>
    /// Gets the second item.
    /// </summary>
    public double Item2
        => Origin.Y;

    /// <summary>
    /// Gets the third item.
    /// </summary>
    public double Item3
        => Origin.Z;

    /// <summary>
    /// Gets the x component.
    /// </summary>
    public double X
        => Origin.X;

    /// <summary>
    /// Gets the y component.
    /// </summary>
    public double Y
        => Origin.Y;

    /// <summary>
    /// Gets the z component.
    /// </summary>
    public double Z
        => Origin.Z;
    
    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public double this[int index] 
        => index switch
        {
            0 => X,
            1 => Y,
            2 => Z,
            _ => Float64Scalar.Zero
        };

    /// <summary>
    /// Gets the origin.
    /// </summary>
    public LinFloat64Vector3D Origin { get; }

    /// <summary>
    /// Gets the direction 1.
    /// </summary>
    public LinFloat64Vector3D Direction1 { get; }

    /// <summary>
    /// Gets the direction 2.
    /// </summary>
    public LinFloat64Vector3D Direction2 { get; }

    /// <summary>
    /// Gets the direction 3.
    /// </summary>
    public LinFloat64Vector3D Direction3 { get; }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64AffineFrame3D(LinFloat64Vector3D origin, LinFloat64Vector3D direction1, LinFloat64Vector3D direction2, LinFloat64Vector3D direction3)
    {
        Origin = origin;
        Direction1 = direction1;
        Direction2 = direction2;
        Direction3 = direction3;

        Debug.Assert(IsValid());
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return Origin.IsValid() &&
               Direction1.IsValid() &&
               Direction2.IsValid() &&
               Direction3.IsValid();
    }

    /// <summary>
    /// Determines whether this object is frame 3-D.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsFrame3D()
    {
        if (LinFloat64Vector3DUtils.L2NormSquared(Direction1).IsNearZero()) return false;
        if (LinFloat64Vector3DUtils.L2NormSquared(Direction2).IsNearZero()) return false;
        if (LinFloat64Vector3DUtils.L2NormSquared(Direction3).IsNearZero()) return false;

        return true;
    }

    /// <summary>
    /// Determines whether this object is right handed.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsRightHanded()
    {
        return Direction1.Determinant(Direction2, Direction3) > 0.0d;
    }

    /// <summary>
    /// Determines whether this object is left handed.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsLeftHanded()
    {
        return Direction1.Determinant(Direction2, Direction3) < 0.0d;
    }

    /// <summary>
    /// Gets the local vector.
    /// </summary>
    /// <param name="u">The u.</param>
    /// <param name="v">The vector.</param>
    /// <param name="w">The w.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetLocalVector(double u, double v, double w)
    {
        return u * Direction1 +
               v * Direction2 +
               w * Direction3;
    }

    /// <summary>
    /// Gets the local vector.
    /// </summary>
    /// <param name="scalarList">The scalar list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetLocalVector(ITriplet<double> scalarList)
    {
        return scalarList.Item1 * Direction1 +
               scalarList.Item2 * Direction2 +
               scalarList.Item3 * Direction3;
    }

    /// <summary>
    /// Gets the local point.
    /// </summary>
    /// <param name="scalarList">The scalar list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetLocalPoint(ITriplet<double> scalarList)
    {
        return Origin +
               scalarList.Item1 * Direction1 +
               scalarList.Item2 * Direction2 +
               scalarList.Item3 * Direction3;
    }

    /// <summary>
    /// Gets the local point.
    /// </summary>
    /// <param name="u">The u.</param>
    /// <param name="v">The vector.</param>
    /// <param name="w">The w.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetLocalPoint(double u, double v, double w)
    {
        return Origin +
               u * Direction1 +
               v * Direction2 +
               w * Direction3;
    }
}