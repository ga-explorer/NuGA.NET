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
        return new LinFloat64VectorToVectorRotation4D(
            sourceVector.ToLinVector4D(),
            sourceVector.ToLinVector4D()
        );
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
        if (angle.RadiansValue.IsNearZero())
            return new LinFloat64VectorToVectorRotation4D(sourceVector, sourceVector);

        // Compute a rotated version of v in the u-v rotational plane by the given angle
        var vFinal = sourceVector.RotateToUnitLinVector4D(targetVector, angle);

        return new LinFloat64VectorToVectorRotation4D(sourceVector, vFinal);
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

    /// <summary>
    /// True when this is a 180-degree rotation, a case represented specially
    /// (the half-angle vector (TargetVector - AngleCos * SourceVector) / (1 + AngleCos)
    /// degenerates to 0/0 there).
    /// </summary>
    private bool IsHalfTurn
        => AngleCos <= -1d + 1e-15d;

    /// <inheritdoc />
    public override LinFloat64PolarAngle Angle
        => AngleCos.ArcCos().RadiansToPolarAngle();


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64VectorToVectorRotation4D"/> type.
    /// </summary>
    /// <param name="rotationVectors">The rotation vectors.</param>
    internal LinFloat64VectorToVectorRotation4D(Triplet<double[]> rotationVectors)
    {
        var (sourceVector, targetOrthogonalVector, targetVector) =
            rotationVectors;

        Debug.Assert(
            sourceVector.Length == targetVector.Length &&
            sourceVector.L2NormSquared().IsNearOne() &&
            targetVector.L2NormSquared().IsNearOne()
        );

        SourceVector = sourceVector.ToLinVector4D();
        TargetVector = targetVector.ToLinVector4D();

        AngleCos = TargetVector.VectorDot(SourceVector).Clamp(-1d, 1d);

        Debug.Assert(
            !AngleCos.IsNearMinusOne()
        );

        TargetOrthogonalVector = targetOrthogonalVector.ToLinVector4D();

        Debug.Assert(
            LinFloat64Vector4DUtils.L2NormSquared((TargetOrthogonalVector - (TargetVector - AngleCos * SourceVector) / (1d + AngleCos))).IsNearZero()
        );
    }

    private LinFloat64VectorToVectorRotation4D(LinFloat64Vector4D sourceVector, LinFloat64Vector4D targetVector)
    {
        Debug.Assert(
            sourceVector.IsNearUnit() &&
            targetVector.IsNearUnit()
        );

        SourceVector = sourceVector;
        TargetVector = targetVector;

        AngleCos = TargetVector.VectorDot(SourceVector).Clamp(-1d, 1d);

        // Half turn (target = -source): the half-angle vector below is 0/0,
        // so pick an arbitrary unit vector orthogonal to the source vector as
        // the second direction of the rotation plane - the same convention as
        // the n-D LinFloat64VectorToVectorRotation.GetRotationPlane.
        if (IsHalfTurn)
        {
            TargetOrthogonalVector = sourceVector.GetUnitNormal();
            return;
        }

        TargetOrthogonalVector = (TargetVector - AngleCos * SourceVector) / (1d + AngleCos);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return
            SourceVector.IsNearUnit() &&
            TargetVector.IsNearUnit() &&
            (!IsHalfTurn ||
             TargetOrthogonalVector.IsNearUnit() &&
             TargetOrthogonalVector.IsNearOrthogonalTo(SourceVector));
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D ProjectOnRotationPlane(LinFloat64Vector4D vector)
    {
        // For a half turn the rotation plane is (SourceVector, TargetOrthogonalVector)
        // and 1 - AngleCos^2 below is zero
        if (IsHalfTurn)
        {
            var uDot = vector.VectorDot(SourceVector);
            var nDot = vector.VectorDot(TargetOrthogonalVector);

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(SourceVector, uDot)
                .AddVector(TargetOrthogonalVector, nDot)
                .GetVector();
        }

        var (xuDot, xvDot) = vector.VectorDot(SourceVector, TargetVector);
        var bivectorNormSquaredInv = 1d / (1d - AngleCos * AngleCos);

        var uScalar = (xuDot - xvDot * AngleCos) * bivectorNormSquaredInv;
        var vScalar = (xvDot - xuDot * AngleCos) * bivectorNormSquaredInv;

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(SourceVector, uScalar)
            .AddVector(TargetVector, vScalar)
            .GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0
        );

        // 180-degree rotation in the plane (SourceVector, TargetOrthogonalVector)
        if (IsHalfTurn)
        {
            var s = SourceVector[basisIndex];
            var r = TargetOrthogonalVector[basisIndex];

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(SourceVector, -2d * s)
                .AddVector(TargetOrthogonalVector, -2d * r)
                .AddTerm(basisIndex, 1d)
                .GetVector();
        }
        else
        {
            var r = TargetOrthogonalVector[basisIndex];
            var s = SourceVector[basisIndex];
            var rsPlus = r + s;
            var rsMinus = r - s;

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(SourceVector, -rsPlus)
                .AddVector(TargetVector, -rsMinus)
                .AddTerm(basisIndex, 1d)
                .GetVector();
        }
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        // 180-degree rotation in the plane (SourceVector, TargetOrthogonalVector)
        if (IsHalfTurn)
        {
            var s = vector.VectorDot(SourceVector);
            var r = vector.VectorDot(TargetOrthogonalVector);

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(vector)
                .AddVector(SourceVector, -2d * s)
                .AddVector(TargetOrthogonalVector, -2d * r)
                .GetVector();
        }
        else
        {
            var (r, s) = vector.VectorDot(TargetOrthogonalVector, SourceVector);
            var rsPlus = r + s;
            var rsMinus = r - s;

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(vector)
                .AddVector(SourceVector, -rsPlus)
                .AddVector(TargetVector, -rsMinus)
                .GetVector();
        }
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D MapVectorProjection(LinFloat64Vector4D vector)
    {
        // 180-degree rotation in the plane (SourceVector, TargetOrthogonalVector)
        if (IsHalfTurn)
        {
            var s = vector.VectorDot(SourceVector);
            var r = vector.VectorDot(TargetOrthogonalVector);

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(SourceVector, -s)
                .AddVector(TargetOrthogonalVector, -r)
                .GetVector();
        }
        else
        {
            var (r, s) = vector.VectorDot(TargetOrthogonalVector, SourceVector);

            var uScalar = r / (AngleCos - 1d);
            var vScalar = s - uScalar * AngleCos;

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(SourceVector, uScalar)
                .AddVector(TargetVector, vScalar)
                .GetVector();
        }
    }


    /// <summary>
    /// Gets the vector to vector rotation inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorToVectorRotation4D GetVectorToVectorRotationInverse()
    {
        return new LinFloat64VectorToVectorRotation4D(
            TargetVector,
            SourceVector
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64SimpleRotationBase4D GetSimpleVectorRotationInverse()
    {
        return GetVectorToVectorRotationInverse();
    }
}