using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.LinearMaps.Space4D.Rotation;

/// <summary>
/// Represents a vector to vector rotation 4-D.
/// </summary>
public sealed class LinFloat64VectorToVectorRotation4D :
    LinFloat64VectorToVectorRotationBase4D
{
    /// <summary>
    /// Creates a vector to vector rotation 4-D identity.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotation4D CreateIdentity()
    {
        var u = LinFloat64Vector4D.E1;

        return new LinFloat64VectorToVectorRotation4D(u, u);
    }

    /// <summary>
    /// Creates a vector to vector rotation 4-D identity.
    /// </summary>
    /// <param name="sourceVector">The source vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotation4D CreateIdentity(ILinFloat64Vector4D sourceVector)
    {
        var u = sourceVector.ToUnitLinVector4D();

        return new LinFloat64VectorToVectorRotation4D(u, u);
    }

    /// <summary>
    /// Creates a vector to vector rotation 4-D.
    /// </summary>
    /// <param name="sourceVector">The source vector.</param>
    /// <param name="targetVector">The target vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotation4D Create(ILinFloat64Vector4D sourceVector, ILinFloat64Vector4D targetVector)
    {
        // The rotation is defined by the directions only; normalize both vectors.
        return new LinFloat64VectorToVectorRotation4D(
            sourceVector.ToUnitLinVector4D(),
            targetVector.ToUnitLinVector4D()
        );
    }

    /// <summary>
    /// Creates a vector to vector rotation 4-D.
    /// </summary>
    /// <param name="sourceVector">The source vector.</param>
    /// <param name="targetVector">The target vector.</param>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotation4D Create(LinFloat64Vector4D sourceVector, LinFloat64Vector4D targetVector, ILinFloat64Angle angle)
    {
        // The plane is spanned by both vectors, and the source vector is rotated
        // towards the target vector by the given angle
        var u = sourceVector.ToUnitLinVector4D();
        var (n, _, _) = GetRotationPlane(u, targetVector.ToUnitLinVector4D());

        // A rotation by θ > π in the plane (u, n) is a rotation by 2π - θ in (u, -n)
        var cos = angle.CosValue;
        var sin = angle.SinValue;

        return sin < 0d
            ? new LinFloat64VectorToVectorRotation4D(u, -n, cos, -sin)
            : new LinFloat64VectorToVectorRotation4D(u, n, cos, sin);
    }


    /// <summary>
    /// Creates a rotation from an orthonormal basis (u, n) of the rotation plane
    /// and the cosine and sine of a rotation angle in [0, π]
    /// </summary>
    internal static LinFloat64VectorToVectorRotation4D CreateFromPlane(LinFloat64Vector4D u, LinFloat64Vector4D n, double cos, double sin)
    {
        return new LinFloat64VectorToVectorRotation4D(u, n, cos, sin);
    }

    /// <summary>
    /// Creates a vector to vector rotation 4-D from complex eigen pair.
    /// </summary>
    /// <param name="eigenValue">The eigen value.</param>
    /// <param name="eigenVector">The eigen vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotation4D CreateFromComplexEigenPair(Complex eigenValue, MathNet.Numerics.LinearAlgebra.Vector<Complex> eigenVector)
    {
        var angle = eigenValue.GetPhaseAsPolarAngle();

        //TODO: Why is this the correct one, but not the reverse??!!
        var u = eigenVector.Imaginary().ToVector4D();
        var v = eigenVector.Real().ToVector4D();

        return Create(u, v, angle);
    }

    /// <summary>
    /// Creates a vector to vector rotation 4-D from complex eigen pair.
    /// </summary>
    /// <param name="realValue">The real value.</param>
    /// <param name="imagValue">The imag value.</param>
    /// <param name="realVector">The real vector.</param>
    /// <param name="imagVector">The imag vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotation4D CreateFromComplexEigenPair(double realValue, double imagValue, double[] realVector, double[] imagVector)
    {
        var angle = new Complex(realValue, imagValue).GetPhaseAsPolarAngle();

        //TODO: Why is this the correct one, but not the reverse??!!
        var u = imagVector.ToLinVector4D();
        var v = realVector.ToLinVector4D();

        return Create(u, v, angle);
    }


    /// <inheritdoc />
    public override LinFloat64Vector4D SourceVector { get; }

    /// <inheritdoc />
    public override LinFloat64Vector4D TargetOrthogonalVector { get; }

    /// <inheritdoc />
    public override LinFloat64Vector4D TargetVector { get; }

    /// <inheritdoc />
    public override double AngleCos { get; }

    /// <inheritdoc />
    public override double AngleSin { get; }

    /// <inheritdoc />
    public override LinFloat64Vector4D PlaneUnitNormal { get; }

    /// <inheritdoc />
    public override LinFloat64PolarAngle Angle
        => LinFloat64PolarAngle.FromVector(AngleCos, AngleSin);


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64VectorToVectorRotation4D"/> type.
    /// </summary>
    /// <param name="rotationVectors">The rotation vectors.</param>
    internal LinFloat64VectorToVectorRotation4D(Triplet<double[]> rotationVectors)
    {
        var (sourceVector, _, targetVector) =
            rotationVectors;

        SourceVector = sourceVector.ToLinVector4D().ToUnitLinVector4D();
        TargetVector = targetVector.ToLinVector4D().ToUnitLinVector4D();

        (PlaneUnitNormal, AngleCos, AngleSin) = GetRotationPlane(SourceVector, TargetVector);
        TargetOrthogonalVector = GetTargetOrthogonalVector(PlaneUnitNormal, AngleCos, AngleSin);
    }

    private LinFloat64VectorToVectorRotation4D(LinFloat64Vector4D sourceVector, LinFloat64Vector4D planeUnitNormal, double angleCos, double angleSin)
    {
        SourceVector = sourceVector;
        PlaneUnitNormal = planeUnitNormal;
        AngleCos = angleCos;
        AngleSin = angleSin;
        TargetVector = angleCos * sourceVector + angleSin * planeUnitNormal;
        TargetOrthogonalVector = GetTargetOrthogonalVector(planeUnitNormal, angleCos, angleSin);
    }

    private LinFloat64VectorToVectorRotation4D(LinFloat64Vector4D sourceVector, LinFloat64Vector4D targetVector)
    {
        SourceVector = sourceVector;
        TargetVector = targetVector;

        (PlaneUnitNormal, AngleCos, AngleSin) = GetRotationPlane(sourceVector, targetVector);
        TargetOrthogonalVector = GetTargetOrthogonalVector(PlaneUnitNormal, AngleCos, AngleSin);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return
            SourceVector.IsNearUnit() &&
            TargetVector.IsNearUnit() &&
            PlaneUnitNormal.IsNearUnit() &&
            PlaneUnitNormal.IsNearOrthogonalTo(SourceVector);
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D ProjectOnRotationPlane(LinFloat64Vector4D vector)
    {
        return ProjectInPlane(vector);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapBasisVector(int basisIndex)
    {
        return RotateBasisVectorInPlane(basisIndex);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        return RotateInPlane(vector);
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D MapVectorProjection(LinFloat64Vector4D vector)
    {
        return RotateProjectionInPlane(vector);
    }


    /// <summary>
    /// Gets the vector to vector rotation inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorToVectorRotation4D GetVectorToVectorRotationInverse()
    {
        return CreateFromPlane(
            TargetVector,
            AngleSin * SourceVector - AngleCos * PlaneUnitNormal,
            AngleCos,
            AngleSin
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64SimpleRotationBase4D GetSimpleVectorRotationInverse()
    {
        return GetVectorToVectorRotationInverse();
    }
}