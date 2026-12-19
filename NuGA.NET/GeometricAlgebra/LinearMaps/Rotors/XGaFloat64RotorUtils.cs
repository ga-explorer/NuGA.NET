using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;

/// <summary>
/// Extension methods and helper functions for rotor operations.
/// </summary>
public static class XGaFloat64RotorUtils
{
    /// <summary>
    /// A unit vector orthogonal (in the Euclidean sense) to the given non-zero vector,
    /// lying in the span of the basis vectors the vector uses, plus one neighboring
    /// basis vector when the vector is a multiple of a single basis vector.
    /// </summary>
    /// <param name="vector">A non-zero vector.</param>
    /// <returns>A unit vector orthogonal to <paramref name="vector"/>.</returns>
    public static XGaFloat64Vector GetEuclideanUnitNormal(this XGaFloat64Vector vector)
    {
        var processor = vector.Processor;
        var unitVector = vector.DivideByEMagnitude();

        if (unitVector.Count == 1)
        {
            // A multiple of a basis vector e_k: e_(k+1) is orthogonal to it
            var k = unitVector.Ids.First().FirstIndex;

            return processor.VectorTerm(k == 0 ? 1 : k - 1);
        }

        // Gram-Schmidt step on the basis vector along which the vector has its
        // smallest component; this keeps the result well conditioned
        var (minId, _) = unitVector.GetMinScalarMagnitudeIdScalar();
        var basisVector = processor.VectorTerm(minId.FirstIndex);

        var normal = basisVector - unitVector.Times(unitVector.ESp(basisVector));

        return normal.DivideByEMagnitude();
    }

    /// <summary>
    /// Computes the cosine and sine of half the angle between two vectors and the
    /// unit plane of the rotation taking <paramref name="sourceVector"/> to the
    /// direction of <paramref name="targetVector"/> (Euclidean metric).
    /// </summary>
    /// <remarks>
    /// The angle is computed with <c>atan2(|v ∧ u|, v · u)</c> from unit vectors, which
    /// is accurate over the whole range [0, π] (unlike <c>acos(v · u)</c>, which loses
    /// half the significant digits near 0 and π). When the vectors are anti-parallel
    /// (or nearly so, where <c>v ∧ u</c> carries no reliable direction) the rotation
    /// plane is spanned by the source vector and a vector normal to it.
    /// </remarks>
    /// <param name="sourceVector">The non-zero vector being rotated.</param>
    /// <param name="targetVector">The non-zero vector giving the target direction.</param>
    /// <returns>
    /// The cosine and sine of half the rotation angle, and the unit 2-blade
    /// <c>(v ∧ u) / |v ∧ u|</c> of the rotation plane (zero when no rotation is needed).
    /// The rotor is <c>cos(θ/2) + sin(θ/2) B</c>.
    /// </returns>
    public static (double CosHalfAngle, double SinHalfAngle, XGaFloat64Bivector UnitPlane) GetEuclideanRotationHalfAngleAndPlane(XGaFloat64Vector sourceVector, XGaFloat64Vector targetVector)
    {
        var sourceNorm = sourceVector.EMagnitude();
        var targetNorm = targetVector.EMagnitude();

        if (!(sourceNorm > 0) || !(targetNorm > 0) || !double.IsFinite(sourceNorm) || !double.IsFinite(targetNorm))
            throw new ArgumentException("The source and target vectors must be finite and non-zero");

        var u = sourceVector.Divide(sourceNorm);
        var v = targetVector.Divide(targetNorm);

        var plane = v.Op(u);
        var sinAngle = plane.EMagnitude();
        var cosAngle = v.ESp(u);

        if (cosAngle < 0 && sinAngle < 1e-8)
        {
            // Nearly anti-parallel: v ∧ u is dominated by rounding, so rotate
            // in a well defined plane containing the source vector instead
            plane = u.GetEuclideanUnitNormal().Op(u);
            plane = plane.Divide(plane.EMagnitude());
        }
        else if (sinAngle == 0)
        {
            return (1d, 0d, sourceVector.Processor.BivectorZero);
        }
        else
        {
            plane = plane.Divide(sinAngle);
        }

        var halfAngle = 0.5 * Math.Atan2(sinAngle, cosAngle);

        return (Math.Cos(halfAngle), Math.Sin(halfAngle), plane);
    }
    

    /// <summary>
    /// Create a pure Euclidean rotor that rotates the given source vector into the target vector
    /// </summary>
    /// <param name="sourceVector">The vector being mapped.</param>
    /// <param name="targetVector">The vector giving the target direction.</param>
    /// <param name="assumeUnitVectors">If true, the input vectors are assumed to have unit norm (no normalization is done).</param>
    /// <returns>The Euclidean pure rotor.</returns>
    public static XGaFloat64PureScalingRotor CreateEuclideanPureRotor(this LinFloat64Vector2D sourceVector, LinFloat64Vector2D targetVector, bool assumeUnitVectors = false)
    {
        return sourceVector.ToXGaVector().CreateEuclideanPureRotor(
            targetVector.ToXGaVector(),
            assumeUnitVectors
        );
    }

    /// <summary>
    /// Create a pure Euclidean rotor that rotates the given source vector into the target vector
    /// </summary>
    /// <param name="sourceVector">The vector being mapped.</param>
    /// <param name="targetVector">The vector giving the target direction.</param>
    /// <param name="assumeUnitVectors">If true, the input vectors are assumed to have unit norm (no normalization is done).</param>
    /// <returns>The Euclidean pure rotor.</returns>
    public static XGaFloat64PureScalingRotor CreateEuclideanPureRotor(this LinFloat64Vector3D sourceVector, LinFloat64Vector3D targetVector, bool assumeUnitVectors = false)
    {
        return sourceVector.ToXGaVector().CreateEuclideanPureRotor(
            targetVector.ToXGaVector(),
            assumeUnitVectors
        );
    }

    /// <summary>
    /// Create a scaled pure Euclidean rotor that rotates and
    /// scales the given source vector into the target vector
    /// </summary>
    /// <param name="sourceVector">The vector being mapped.</param>
    /// <param name="targetVector">The vector giving the target direction.</param>
    /// <returns>The Euclidean pure scaling rotor.</returns>
    public static XGaFloat64PureScalingRotor CreateEuclideanPureScalingRotor(this LinFloat64Vector2D sourceVector, LinFloat64Vector2D targetVector)
    {
        return sourceVector.ToXGaVector().CreateEuclideanPureScalingRotor(
            targetVector.ToXGaVector()
        );
    }

    /// <summary>
    /// Create a scaled pure Euclidean rotor that rotates and
    /// scales the given source vector into the target vector
    /// </summary>
    /// <param name="sourceVector">The vector being mapped.</param>
    /// <param name="targetVector">The vector giving the target direction.</param>
    /// <returns>The Euclidean pure scaling rotor.</returns>
    public static XGaFloat64PureScalingRotor CreateEuclideanPureScalingRotor(this LinFloat64Vector3D sourceVector, LinFloat64Vector3D targetVector)
    {
        return sourceVector.ToXGaVector().CreateEuclideanPureScalingRotor(
            targetVector.ToXGaVector()
        );
    }
}