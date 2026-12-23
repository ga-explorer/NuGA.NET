using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Rotation;

/// <summary>
/// Represents an axis to vector rotation.
/// </summary>
public sealed class LinFloat64AxisToVectorRotation :
    LinFloat64PlanarRotation
{
    /// <summary>
    /// Creates an axis to vector rotation from spanning vector.
    /// </summary>
    /// <param name="basisAxis1">The first basis axis.</param>
    /// <param name="spanningVector2">The second spanning vector.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64AxisToVectorRotation CreateFromSpanningVector(LinBasisVector basisAxis1, LinFloat64Vector spanningVector2, LinFloat64PolarAngle rotationAngle)
    {
        Debug.Assert(
            !spanningVector2.IsNearParallelTo(basisAxis1)
        );

        var vSpaceDimensions = 
            Math.Max(
                2,
                Math.Max(
                    basisAxis1.VSpaceDimensions, 
                    spanningVector2.VSpaceDimensions
                )
            );

        var basisVector2 =
            spanningVector2.IsNearOppositeToUnit(basisAxis1)
                ? basisAxis1.GetUnitNormal(vSpaceDimensions).ToLinVector()
                : spanningVector2.RejectOnUnitVector(basisAxis1).ToUnitLinVector();

        return new LinFloat64AxisToVectorRotation(
            basisAxis1,
            basisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Creates an axis to vector rotation from orthogonal vector.
    /// </summary>
    /// <param name="basisAxis1">The first basis axis.</param>
    /// <param name="spanningVector2">The second spanning vector.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64AxisToVectorRotation CreateFromOrthogonalVector(LinBasisVector basisAxis1, LinFloat64Vector spanningVector2, LinFloat64PolarAngle rotationAngle)
    {
        var basisVector2 = spanningVector2.DivideByENorm();

        return new LinFloat64AxisToVectorRotation(
            basisAxis1,
            basisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Creates an axis to vector rotation from orthonormal vector.
    /// </summary>
    /// <param name="basisAxis1">The first basis axis.</param>
    /// <param name="basisVector2">The second basis vector.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64AxisToVectorRotation CreateFromOrthonormalVector(LinBasisVector basisAxis1, LinFloat64Vector basisVector2, LinFloat64PolarAngle rotationAngle)
    {
        return new LinFloat64AxisToVectorRotation(
            basisAxis1,
            basisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Creates the rotation in the plane of the basis vector <paramref name="basisAxis1"/>
    /// and <paramref name="rotatedVector"/> that takes the axis to the direction of the
    /// vector (short or long arc). For (anti-)parallel vectors an arbitrary plane
    /// containing the axis is chosen.
    /// </summary>
    public static LinFloat64AxisToVectorRotation CreateFromRotatedVector(LinBasisVector basisAxis1, LinFloat64Vector rotatedVector, bool useShortArc = true)
    {
        // A rotation plane needs at least two dimensions, even when both vectors
        // lie on the first axis
        var vSpaceDimensions = 
            Math.Max(
                2,
                Math.Max(
                    basisAxis1.VSpaceDimensions, 
                    rotatedVector.VSpaceDimensions
                )
            );

        var (basisVector2, rotationAngle) =
            LinFloat64VectorToVectorRotation.GetRotationPlane(
                basisAxis1.ToLinVector(),
                rotatedVector,
                useShortArc,
                () => basisAxis1.GetUnitNormal(vSpaceDimensions).ToLinVector()
            );

        return new LinFloat64AxisToVectorRotation(
            basisAxis1,
            basisVector2,
            rotationAngle
        );
    }

    /// <inheritdoc />
    public LinBasisVector BasisAxis1 { get; }

    /// <inheritdoc />
    public override LinFloat64Vector BasisVector1 { get; }

    /// <inheritdoc />
    public override LinFloat64Vector BasisVector2 { get; }


    private LinFloat64AxisToVectorRotation(LinBasisVector basisAxis1, LinFloat64Vector basisVector2, LinFloat64PolarAngle rotationAngle)
        : base(rotationAngle)
    {
        BasisAxis1 = basisAxis1;
        BasisVector1 = BasisAxis1.ToLinVector();
        BasisVector2 = basisVector2;

        Debug.Assert(IsValid());
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override Pair<double> BasisESp(int axisIndex)
    {
        return new Pair<double>(
            axisIndex == BasisAxis1.Index ? BasisAxis1.Sign.ToFloat64() : 0d,
            BasisVector2.GetComponent(axisIndex)
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override Pair<double> BasisESp(LinBasisVector axis)
    {
        return new Pair<double>(
            axis.Index == BasisAxis1.Index ? (axis.Sign * BasisAxis1.Sign).ToFloat64() : 0d,
            BasisVector2.ESp(axis)
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override Pair<double> BasisESp(LinFloat64Vector vector)
    {
        return new Pair<double>(
            vector.ESp(BasisAxis1),
            vector.ESp(BasisVector2)
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0
        );

        // Compute the projection components of the given vector on
        // the orthonormal basis vectors defining the plane of rotation
        var (vpx, vpy) = BasisESp(basisIndex);

        var rotationAngleCosMinusOne = RotationAngleCos - 1d;

        // Compute the scalar factors of u1, u2
        var u1Scalar = rotationAngleCosMinusOne * vpx - RotationAngleSin * vpy;
        var u2Scalar = rotationAngleCosMinusOne * vpy + RotationAngleSin * vpx;

        // The final rotated vector
        return LinFloat64VectorComposer
            .Create()
            .SetVector(BasisAxis1, u1Scalar)
            .AddVector(BasisVector2, u2Scalar)
            .AddTerm(basisIndex, 1d)
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapVector(LinFloat64Vector vector)
    {
        // Compute the projection components of the given vector on
        // the orthonormal basis vectors defining the plane of rotation
        var (vpx, vpy) = BasisESp(vector);

        var rotationAngleCosMinusOne = RotationAngleCos - 1d;

        // Compute the scalar factors of u1, u2
        var u1Scalar = rotationAngleCosMinusOne * vpx - RotationAngleSin * vpy;
        var u2Scalar = rotationAngleCosMinusOne * vpy + RotationAngleSin * vpx;

        // The final rotated vector
        return LinFloat64VectorComposer
            .Create()
            .SetVector(vector)
            .AddVector(BasisAxis1, u1Scalar)
            .AddVector(BasisVector2, u2Scalar)
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector1()
    {
        return LinFloat64VectorComposer
            .Create()
            .SetVector(BasisAxis1, RotationAngleCos)
            .AddVector(BasisVector2, RotationAngleSin)
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector2()
    {
        return LinFloat64VectorComposer
            .Create()
            .SetVector(BasisAxis1, -RotationAngleSin)
            .AddVector(BasisVector2, RotationAngleCos)
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector1(ILinFloat64Angle rotationAngle)
    {
        return LinFloat64VectorComposer
            .Create()
            .SetVector(BasisAxis1, rotationAngle.Cos())
            .AddVector(BasisVector2, rotationAngle.Sin())
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector2(ILinFloat64Angle rotationAngle)
    {
        return LinFloat64VectorComposer
            .Create()
            .SetVector(BasisAxis1, -rotationAngle.Sin())
            .AddVector(BasisVector2, rotationAngle.Cos())
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector GetVectorProjection(LinFloat64Vector vector)
    {
        return LinFloat64VectorComposer
            .Create()
            .SetTerm(BasisAxis1.Index, vector[BasisAxis1.Index])
            .AddVector(BasisVector2, vector.ESp(BasisVector2))
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector GetVectorRejection(LinFloat64Vector vector)
    {
        return LinFloat64VectorComposer
            .Create()
            .SetVector(vector)
            .AddTerm(BasisAxis1.Index, -vector[BasisAxis1.Index])
            .AddVector(BasisVector2, -vector.ESp(BasisVector2))
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64PlanarRotation GetInversePlanarRotation()
    {
        return LinFloat64VectorToAxisRotation.CreateFromOrthonormalVector(
            BasisVector2,
            BasisAxis1,
            RotationAngle
        );
    }
}