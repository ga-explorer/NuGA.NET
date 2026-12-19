using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Rotation;

/// <summary>
/// Represents a vector to vector rotation.
/// </summary>
public sealed class LinFloat64VectorToVectorRotation :
    LinFloat64PlanarRotation
{
    /// <summary>
    /// Gets the identity.
    /// </summary>
    public static LinFloat64VectorToVectorRotation Identity { get; }
        = new LinFloat64VectorToVectorRotation(
            0.ToLinVector(),
            1.ToLinVector(),
            LinFloat64PolarAngle.Angle0
        );

    /// <summary>
    /// Creates a vector to vector rotation from spanning vectors.
    /// </summary>
    /// <param name="spanningVector1">The spanning vector 1.</param>
    /// <param name="spanningVector2">The spanning vector 2.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotation CreateFromSpanningVectors(LinFloat64Vector spanningVector1, LinFloat64Vector spanningVector2, LinFloat64PolarAngle rotationAngle)
    {
        Debug.Assert(
            !spanningVector1.IsNearParallelTo(spanningVector2)
        );

        var basisVector1 =
            spanningVector1.ToUnitLinVector();

        var basisVector2 =
            spanningVector2.IsNearOppositeToUnit(basisVector1)
                ? basisVector1.GetUnitNormal()
                : spanningVector2.RejectOnUnitVector(basisVector1).ToUnitLinVector();

        return new LinFloat64VectorToVectorRotation(
            basisVector1,
            basisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Creates a vector to vector rotation from orthogonal vectors.
    /// </summary>
    /// <param name="spanningVector1">The spanning vector 1.</param>
    /// <param name="spanningVector2">The spanning vector 2.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotation CreateFromOrthogonalVectors(LinFloat64Vector spanningVector1, LinFloat64Vector spanningVector2, LinFloat64PolarAngle rotationAngle)
    {
        var basisVector1 = spanningVector1.DivideByENorm();
        var basisVector2 = spanningVector2.DivideByENorm();

        return new LinFloat64VectorToVectorRotation(
            basisVector1,
            basisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Creates a vector to vector rotation from orthonormal vectors.
    /// </summary>
    /// <param name="basisVector1">The basis vector 1.</param>
    /// <param name="basisVector2">The basis vector 2.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotation CreateFromOrthonormalVectors(LinFloat64Vector basisVector1, LinFloat64Vector basisVector2, LinFloat64PolarAngle rotationAngle)
    {
        return new LinFloat64VectorToVectorRotation(
            basisVector1,
            basisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Creates the rotation in the plane of <paramref name="vector"/> and
    /// <paramref name="rotatedVector"/> that takes the direction of the first to the
    /// direction of the second. With <paramref name="useShortArc"/> the angle is in
    /// [0, pi], otherwise the complementary long arc is used. For (anti-)parallel vectors
    /// an arbitrary plane containing <paramref name="vector"/> is chosen.
    /// </summary>
    public static LinFloat64VectorToVectorRotation CreateFromRotatedVector(LinFloat64Vector vector, LinFloat64Vector rotatedVector, bool useShortArc = true)
    {
        var basisVector1 =
            vector.ToUnitLinVector();

        var (basisVector2, rotationAngle) =
            GetRotationPlane(basisVector1, rotatedVector, useShortArc, basisVector1.GetUnitNormal);

        return new LinFloat64VectorToVectorRotation(
            basisVector1,
            basisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Computes the rotation plane and angle taking the unit vector
    /// <paramref name="basisVector1"/> to the direction of <paramref name="rotatedVector"/>.
    /// The angle is computed with atan2(|w_perp|, w . u) instead of acos(w . u), so it is
    /// accurate for nearly parallel and nearly anti-parallel vectors. The second plane
    /// vector is re-orthogonalized (two Gram-Schmidt passes) so the plane basis stays
    /// orthonormal to working precision.
    /// </summary>
    internal static (LinFloat64Vector basisVector2, LinFloat64PolarAngle angle) GetRotationPlane(LinFloat64Vector basisVector1, LinFloat64Vector rotatedVector, bool useShortArc, Func<LinFloat64Vector> getUnitNormal)
    {
        var w = rotatedVector.ToUnitLinVector();
        var cos = w.ESp(basisVector1);
        var rejection = w - basisVector1 * cos;
        var sin = rejection.L2Norm();

        if (sin < 1e-15)
        {
            // Parallel or anti-parallel vectors: any plane containing basisVector1 works
            var angle0 = cos >= 0 ? LinFloat64PolarAngle.Angle0 : LinFloat64PolarAngle.Angle180;

            return (getUnitNormal(), angle0);
        }

        var basisVector2 = rejection / sin;
        basisVector2 = (basisVector2 - basisVector1 * basisVector2.ESp(basisVector1)).ToUnitLinVector();

        return useShortArc
            ? (basisVector2, LinFloat64PolarAngle.FromVector(cos, sin))
            : (-basisVector2, LinFloat64PolarAngle.FromVector(cos, -sin));
    }

    /// <summary>
    /// Creates a vector to vector rotation from complex eigen pair.
    /// </summary>
    /// <param name="eigenValue">The eigen value.</param>
    /// <param name="eigenVector">The eigen vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotation CreateFromComplexEigenPair(Complex eigenValue, MathNet.Numerics.LinearAlgebra.Vector<Complex> eigenVector)
    {
        var rotationAngle = eigenValue.GetPhaseAsPolarAngle();

        //TODO: Why is this the correct one, but not the reverse??!!
        var basisVector1 = eigenVector.Imaginary().ToLinVector(true);
        var basisVector2 = eigenVector.Real().ToLinVector(true);

        return new LinFloat64VectorToVectorRotation(
            basisVector1,
            basisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Creates a vector to vector rotation from complex eigen pair.
    /// </summary>
    /// <param name="realValue">The real value.</param>
    /// <param name="imagValue">The imag value.</param>
    /// <param name="realVector">The real vector.</param>
    /// <param name="imagVector">The imag vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotation CreateFromComplexEigenPair(double realValue, double imagValue, double[] realVector, double[] imagVector)
    {
        var rotationAngle = LinFloat64PolarAngle.FromVector(realValue, imagValue);

        //TODO: Why is this the correct one, but not the reverse??!!
        var basisVector1 = imagVector.ToLinVector(true);
        var basisVector2 = realVector.ToLinVector(true);

        return new LinFloat64VectorToVectorRotation(
            basisVector1,
            basisVector2,
            rotationAngle
        );
    }


    /// <inheritdoc />
    public override LinFloat64Vector BasisVector1 { get; }

    /// <inheritdoc />
    public override LinFloat64Vector BasisVector2 { get; }

    
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64VectorToVectorRotation(LinFloat64Vector basisVector1, LinFloat64Vector basisVector2, LinFloat64PolarAngle rotationAngle)
        : base(rotationAngle)
    {
        BasisVector1 = basisVector1;
        BasisVector2 = basisVector2;

        Debug.Assert(IsValid());
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override Pair<double> BasisESp(int axisIndex)
    {
        return new Pair<double>(
            BasisVector1[axisIndex],
            BasisVector2[axisIndex]
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override Pair<double> BasisESp(LinBasisVector axis)
    {
        return new Pair<double>(
            BasisVector1.GetComponent(axis),
            BasisVector2.GetComponent(axis)
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override Pair<double> BasisESp(LinFloat64Vector vector)
    {
        return new Pair<double>(
            vector.ESp(BasisVector1),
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
            .SetVector(BasisVector1, u1Scalar)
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
            .AddVector(BasisVector1, u1Scalar)
            .AddVector(BasisVector2, u2Scalar)
            .GetLinVector();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector1()
    {
        return LinFloat64VectorComposer
            .Create()
            .SetVector(BasisVector1, RotationAngleCos)
            .AddVector(BasisVector2, RotationAngleSin)
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector2()
    {
        return LinFloat64VectorComposer
            .Create()
            .SetVector(BasisVector1, -RotationAngleSin)
            .AddVector(BasisVector2, RotationAngleCos)
            .GetLinVector();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector1(ILinFloat64Angle rotationAngle)
    {
        return LinFloat64VectorComposer
            .Create()
            .SetVector(BasisVector1, rotationAngle.Cos())
            .AddVector(BasisVector2, rotationAngle.Sin())
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector2(ILinFloat64Angle rotationAngle)
    {
        return LinFloat64VectorComposer
            .Create()
            .SetVector(BasisVector1, -rotationAngle.Sin())
            .AddVector(BasisVector2, rotationAngle.Cos())
            .GetLinVector();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector GetVectorProjection(LinFloat64Vector vector)
    {
        var (vpx, vpy) = BasisESp(vector);

        return LinFloat64VectorComposer
            .Create()
            .SetVector(BasisVector1, vpx)
            .AddVector(BasisVector2, vpy)
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector GetVectorRejection(LinFloat64Vector vector)
    {
        var (vpx, vpy) = BasisESp(vector);

        return LinFloat64VectorComposer
            .Create()
            .SetVector(vector)
            .AddVector(BasisVector1, -vpx)
            .AddVector(BasisVector2, -vpy)
            .GetLinVector();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64PlanarRotation GetInversePlanarRotation()
    {
        return new LinFloat64VectorToVectorRotation(
            BasisVector2,
            BasisVector1,
            RotationAngle
        );
    }

}