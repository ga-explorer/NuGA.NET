using NuGA.NET.Scalars;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.Tuples;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;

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
        return GetEuclideanUnitNormal([vector.DivideByEMagnitude()]);
    }

    /// <summary>
    /// A unit vector orthogonal (in the Euclidean sense) to all the given orthonormal
    /// vectors. It is the normalized rejection of the basis vector that is farthest from
    /// their span; one more basis vector is added only when the given vectors span all
    /// the dimensions they use.
    /// </summary>
    /// <param name="orthonormalVectors">A non-empty list of orthonormal vectors.</param>
    /// <returns>A unit vector orthogonal to the given vectors.</returns>
    internal static XGaFloat64Vector GetEuclideanUnitNormal(IReadOnlyList<XGaFloat64Vector> orthonormalVectors)
    {
        var processor = orthonormalVectors[0].Processor;
        var dimensions = orthonormalVectors.Max(v => v.VSpaceDimensions);

        var normalIndex = dimensions;
        var minProjection = 1d - 1d / (2 * dimensions + 2);

        for (var k = 0; k < dimensions; k++)
        {
            var projection = 0d;

            foreach (var vector in orthonormalVectors)
                projection += vector[k] * vector[k];

            if (projection >= minProjection) continue;

            normalIndex = k;
            minProjection = projection;
        }

        var normal = processor.VectorTerm(normalIndex);

        // Repeat the projections to remove what rounding left behind
        for (var pass = 0; pass < 2; pass++)
            foreach (var vector in orthonormalVectors)
                normal -= vector.Times(normal.ESp(vector));

        return normal.DivideByEMagnitude();
    }

    /// <summary>
    /// Computes the simple rotors taking the vectors of an orthonormal frame, one after the
    /// other, to the vectors of another one. Each rotor keeps the vectors that already
    /// reached their targets fixed, including when a vector is opposite to its target.
    /// </summary>
    /// <param name="sourceVectors">The orthonormal source vectors.</param>
    /// <param name="targetVectors">The orthonormal target vectors.</param>
    /// <param name="order">The indices of the vectors to be rotated, in order.</param>
    /// <returns>The rotors, in the order of their application.</returns>
    internal static IEnumerable<XGaFloat64PureRotor> GetEuclideanFrameRotors(IReadOnlyList<XGaFloat64Vector> sourceVectors, IReadOnlyList<XGaFloat64Vector> targetVectors, IEnumerable<int> order)
    {
        var vectors = sourceVectors.ToArray();
        var fixedVectors = new List<XGaFloat64Vector>();

        foreach (var i in order)
        {
            var (cosHalfAngle, sinHalfAngle, unitPlane) =
                GetEuclideanRotationHalfAngleAndPlane(vectors[i], targetVectors[i], [..fixedVectors]);

            fixedVectors.Add(targetVectors[i]);

            if (sinHalfAngle == 0)
            {
                yield return vectors[i].Processor.IdentityRotor();

                continue;
            }

            var rotor = XGaFloat64PureRotor.Create(cosHalfAngle, unitPlane.Times(sinHalfAngle));

            for (var j = 0; j < vectors.Length; j++)
                vectors[j] = rotor.OmMap(vectors[j]);

            yield return rotor;
        }
    }

    /// <summary>
    /// Computes the two simple rotors taking an ordered pair of vectors to the directions of
    /// another ordered pair. The first rotor takes <paramref name="source1"/> to the direction
    /// of <paramref name="target1"/>. The second one rotates in a plane normal to
    /// <paramref name="target1"/>, so it does not disturb what the first rotor did. The second
    /// source vector reaches the direction of the second target vector exactly only if the
    /// angle between the vectors is the same for the two pairs, otherwise it is taken to the
    /// half-plane of the target vectors.
    /// </summary>
    /// <param name="source1">The first source vector.</param>
    /// <param name="source2">The second source vector.</param>
    /// <param name="target1">The first target vector.</param>
    /// <param name="target2">The second target vector.</param>
    /// <returns>The two rotors, in the order of their application.</returns>
    internal static Pair<XGaFloat64PureRotor> GetEuclideanVectorPairRotors(XGaFloat64Vector source1, XGaFloat64Vector source2, XGaFloat64Vector target1, XGaFloat64Vector target2)
    {
        var rotor1 = source1.CreatePureRotor(target1);

        var u1 = target1.DivideByEMagnitude();
        var s2 = rotor1.OmMap(source2).DivideByEMagnitude();
        var t2 = target2.DivideByEMagnitude();

        for (var pass = 0; pass < 2; pass++)
        {
            s2 -= u1.Times(s2.ESp(u1));
            t2 -= u1.Times(t2.ESp(u1));
        }

        // A pair of parallel vectors is already aligned by the first rotor
        if (s2.EMagnitude().IsNearZero() || t2.EMagnitude().IsNearZero())
            return new Pair<XGaFloat64PureRotor>(rotor1, source1.Processor.IdentityRotor());

        var (cosHalfAngle, sinHalfAngle, unitPlane) =
            GetEuclideanRotationHalfAngleAndPlane(s2, t2, u1);

        var rotor2 = sinHalfAngle == 0
            ? source1.Processor.IdentityRotor()
            : XGaFloat64PureRotor.Create(cosHalfAngle, unitPlane.Times(sinHalfAngle));

        return new Pair<XGaFloat64PureRotor>(rotor1, rotor2);
    }

    /// <summary>
    /// Creates a pure scaling rotor, with a given scaling factor, taking the direction of a
    /// vector to the direction of another one.
    /// </summary>
    /// <param name="sourceVector">The non-zero vector being rotated.</param>
    /// <param name="targetVector">The non-zero vector giving the target direction.</param>
    /// <param name="scalingFactor">The non-negative scaling factor.</param>
    /// <returns>The pure scaling rotor.</returns>
    internal static XGaFloat64PureScalingRotor CreateEuclideanPureScalingRotor(XGaFloat64Vector sourceVector, XGaFloat64Vector targetVector, double scalingFactor)
    {
        var s = Math.Sqrt(scalingFactor);

        var (cosHalfAngle, sinHalfAngle, unitPlane) =
            GetEuclideanRotationHalfAngleAndPlane(sourceVector, targetVector);

        return sinHalfAngle == 0
            ? XGaFloat64PureScalingRotor.Create(sourceVector.Processor, s)
            : XGaFloat64PureScalingRotor.Create(
                s * cosHalfAngle,
                unitPlane.Times(s * sinHalfAngle)
            );
    }

    /// <summary>
    /// The signed basis vector of an axis as a multivector vector.
    /// </summary>
    /// <param name="processor">The geometric algebra processor.</param>
    /// <param name="axis">The signed axis.</param>
    /// <returns>The unit vector of the axis.</returns>
    internal static XGaFloat64Vector AxisVector(this XGaFloat64Processor processor, LinBasisVector axis)
    {
        return processor.VectorTerm(axis.Index, axis.IsPositive ? 1d : -1d);
    }

    /// <summary>
    /// Computes the cosine and sine of half the angle between two vectors and the
    /// unit plane of the rotation taking <paramref name="sourceVector"/> to the
    /// direction of <paramref name="targetVector"/> (Euclidean metric).
    /// </summary>
    /// <remarks>
    /// The plane is found from the unit vector n normal to u in the span of u and v, taken from
    /// the short difference v - u when the angle is acute, and from v + u otherwise. This keeps
    /// full relative accuracy for nearly parallel and nearly anti-parallel vectors. The angle is
    /// <c>atan2(v · n, v · u)</c>, which is accurate over the whole range [0, π] (unlike
    /// <c>acos(v · u)</c>, which loses half the significant digits near 0 and π). When the
    /// vectors are exactly anti-parallel, an arbitrary normal to the source vector is used.
    /// </remarks>
    /// <param name="sourceVector">The non-zero vector being rotated.</param>
    /// <param name="targetVector">The non-zero vector giving the target direction.</param>
    /// <param name="fixedVectors">
    /// Orthonormal vectors, normal to the source and target vectors, that the rotation must keep
    /// fixed. They only affect the choice of plane for anti-parallel vectors.
    /// </param>
    /// <returns>
    /// The cosine and sine of half the rotation angle, and the unit 2-blade
    /// <c>(v ∧ u) / |v ∧ u|</c> of the rotation plane (zero when no rotation is needed).
    /// The rotor is <c>cos(θ/2) + sin(θ/2) B</c>.
    /// </returns>
    public static (double CosHalfAngle, double SinHalfAngle, XGaFloat64Bivector UnitPlane) GetEuclideanRotationHalfAngleAndPlane(XGaFloat64Vector sourceVector, XGaFloat64Vector targetVector, params XGaFloat64Vector[] fixedVectors)
    {
        var sourceNorm = sourceVector.EMagnitude();
        var targetNorm = targetVector.EMagnitude();

        if (!(sourceNorm > 0) || !(targetNorm > 0) || !double.IsFinite(sourceNorm) || !double.IsFinite(targetNorm))
            throw new ArgumentException("The source and target vectors must be finite and non-zero");

        var u = sourceVector.Divide(sourceNorm);
        var v = targetVector.Divide(targetNorm);

        var cosAngle = v.ESp(u);
        var normal = cosAngle < 0 ? v + u : v - u;

        for (var pass = 0; pass < 2; pass++)
            normal -= u.Times(normal.ESp(u));

        var normalNorm = normal.EMagnitude();

        if (normalNorm > 0)
        {
            normal = normal.Divide(normalNorm);
            normal -= u.Times(normal.ESp(u));
            normal = normal.DivideByEMagnitude();
        }
        else if (cosAngle > 0)
        {
            return (1d, 0d, sourceVector.Processor.BivectorZero);
        }
        else
        {
            normal = GetEuclideanUnitNormal([u, ..fixedVectors]);
        }

        var halfAngle = 0.5 * Math.Atan2(v.ESp(normal), cosAngle);

        return (Math.Cos(halfAngle), Math.Sin(halfAngle), normal.Op(u));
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