using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.LinearMaps.Space4D.Reflection;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.LinearMaps.Space4D.Rotation;

/// <summary>
/// The abstract base of all vector to vector rotation 4-D implementations.
/// </summary>
public abstract class LinFloat64VectorToVectorRotationBase4D :
    LinFloat64SimpleRotationBase4D,
    ILinFloat64SimpleVectorToVectorRotation4D
{
    /// <summary>
    /// The unit vector where the rotation starts
    /// </summary>
    public abstract LinFloat64Vector4D SourceVector { get; }

    /// <summary>
    /// A scaled version of the orthogonal component (rejection) of
    /// TargetVector relative to SourceVector
    /// </summary>
    public abstract LinFloat64Vector4D TargetOrthogonalVector { get; }

    /// <summary>
    /// The unit vector where the rotation ends
    /// </summary>
    public abstract LinFloat64Vector4D TargetVector { get; }

    /// <summary>
    /// The dot product of TargetVector and SourceVector
    /// </summary>
    public abstract double AngleCos { get; }

    /// <summary>
    /// The smallest angle between TargetVector and SourceVector
    /// </summary>
    public abstract LinFloat64PolarAngle Angle { get; }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsIdentity()
    {
        return (AngleCos - 1d).IsZero();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsNearIdentity(double tolerance = 1e-12d)
    {
        return (AngleCos - 1d).IsNearZero(tolerance);
    }


    /// <summary>
    /// Projects this object on rotation plane.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public abstract LinFloat64Vector4D ProjectOnRotationPlane(LinFloat64Vector4D vector);

    /// <summary>
    /// Maps the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public abstract LinFloat64Vector4D MapVectorProjection(LinFloat64Vector4D vector);

    //public virtual Float64Tuple4D MapVectorProjection(Float64Tuple4D vector)
    //{
    //    return MapVector(ProjectOnRotationPlane(vector));
    //}

    /// <summary>
    /// Construct middle unit vector between SourceVector and TargetVector
    /// </summary>
    /// <returns>The result.</returns>
    public LinFloat64Vector4D GetMiddleUnitVector()
    {
        // For a half turn (SourceVector + TargetVector == 0) use the second
        // direction of the rotation plane as the middle unit vector
        if (AngleCos <= -1d + 1e-15d)
            return TargetOrthogonalVector.ToUnitLinVector4D();

        var wLengthInv = 1d / (2d + 2d * AngleCos).Sqrt();

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(SourceVector)
            .AddVector(TargetVector)
            .Times(wLengthInv)
            .GetVector();
    }

    /// <summary>
    /// Gets the hyper plane reflection pair.
    /// </summary>
    /// <returns>The result.</returns>
    public Pair<LinFloat64HyperPlaneNormalReflection4D> GetHyperPlaneReflectionPair()
    {
        return new Pair<LinFloat64HyperPlaneNormalReflection4D>(
            LinFloat64HyperPlaneNormalReflection4D.Create(SourceVector),
            LinFloat64HyperPlaneNormalReflection4D.Create(GetMiddleUnitVector())
        );
    }

    /// <summary>
    /// Compute a rotated version of u in the u-v rotational plane by the given angle
    /// </summary>
    /// <param name="angle1">The angle 1.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector4D GetRotatedSourceVector(ILinFloat64Angle angle1)
    {
        var scalar1 = angle1.CosValue;
        var scalar2 = angle1.SinValue / LinFloat64Vector4DUtils.L2Norm(TargetOrthogonalVector);

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(SourceVector, scalar1)
            .AddVector(TargetOrthogonalVector, scalar2)
            .GetVector();
    }

    /// <summary>
    /// Gets the rotated source vector pair.
    /// </summary>
    /// <param name="angle1">The angle 1.</param>
    /// <param name="angle2">The angle 2.</param>
    /// <returns>The result.</returns>
    public Pair<LinFloat64Vector4D> GetRotatedSourceVectorPair(ILinFloat64Angle angle1, ILinFloat64Angle angle2)
    {
        var norm = LinFloat64Vector4DUtils.L2Norm(TargetOrthogonalVector);

        var scalar1 = angle1.CosValue;
        var scalar2 = angle1.SinValue / norm;

        var v1 =
            LinFloat64Vector4DComposer
                .Create()
                .SetVector(SourceVector, scalar1)
                .AddVector(TargetOrthogonalVector, scalar2)
                .GetVector();

        scalar1 = angle2.CosValue;
        scalar2 = angle2.SinValue / norm;

        var v2 =
            LinFloat64Vector4DComposer
                .Create()
                .SetVector(SourceVector, scalar1)
                .AddVector(TargetOrthogonalVector, scalar2)
                .GetVector();

        return new Pair<LinFloat64Vector4D>(v1, v2);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64HyperPlaneNormalReflectionSequence4D ToHyperPlaneReflectionSequence()
    {
        var reflection =
            LinFloat64HyperPlaneNormalReflectionSequence4D.Create();

        var (r1, r2) =
            GetHyperPlaneReflectionPair();

        reflection
            .AppendMap(r1)
            .AppendMap(r2);

        return reflection;
    }
}