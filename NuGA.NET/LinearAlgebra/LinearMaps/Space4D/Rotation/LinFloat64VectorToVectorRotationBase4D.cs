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


    /// <summary>
    /// The sine of the rotation angle. The angle of these rotations is always
    /// in [0, π], so this value is never negative.
    /// </summary>
    public virtual double AngleSin
        => ((1d - AngleCos) * (1d + AngleCos)).Clamp(0d, 1d).Sqrt();

    /// <summary>
    /// The unit vector that completes <see cref="SourceVector"/> to an orthonormal
    /// basis (u, n) of the rotation plane, oriented so that the target vector is
    /// cos(θ) u + sin(θ) n.
    /// </summary>
    public virtual LinFloat64Vector4D PlaneUnitNormal
        => TargetOrthogonalVector.ToUnitLinVector4D();

    /// <summary>
    /// Finds the rotation plane taking the unit vector u to the unit vector v by the
    /// short arc: v = cos(θ) u + sin(θ) n. The normal n is orthogonalized twice, so it
    /// stays orthogonal to u for nearly parallel and nearly opposite vectors. For
    /// parallel or opposite vectors, n is an arbitrary unit vector orthogonal to u.
    /// </summary>
    protected static (LinFloat64Vector4D Normal, double Cos, double Sin) GetRotationPlane(LinFloat64Vector4D u, LinFloat64Vector4D v)
    {
        var cos = v.VectorDot(u).Clamp(-1d, 1d);
        var rejection = v - cos * u;
        var sin = LinFloat64Vector4DUtils.L2Norm(rejection);

        if (sin < 1e-15d)
            return (u.GetUnitNormal(), cos >= 0d ? 1d : -1d, 0d);

        var n = rejection / sin;
        n = (n - n.VectorDot(u) * u).ToUnitLinVector4D();

        return (n, cos, sin);
    }

    /// <summary>
    /// The vector tan(θ/2) n used by the public <see cref="TargetOrthogonalVector"/>
    /// member, computed without cancellation. For a half turn it is the unit vector n.
    /// </summary>
    protected static LinFloat64Vector4D GetTargetOrthogonalVector(LinFloat64Vector4D n, double cos, double sin)
    {
        if (cos >= 0d) return sin / (1d + cos) * n;

        return sin == 0d ? n : (1d - cos) / sin * n;
    }

    /// <summary>
    /// Rotates a vector using the orthonormal basis (u, n) of the rotation plane:
    /// x + ((cosθ-1) a - sinθ b) u + ((cosθ-1) b + sinθ a) n, where a = x·u, b = x·n.
    /// Valid with the same accuracy for all angles, including half turns.
    /// </summary>
    protected LinFloat64Vector4D RotateInPlane(ILinFloat64Vector4D vector)
    {
        var u = SourceVector;
        var n = PlaneUnitNormal;
        var a = vector.VectorDot(u);
        var b = vector.VectorDot(n);
        var c = AngleCos - 1d;
        var s = AngleSin;

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(vector)
            .AddVector(u, c * a - s * b)
            .AddVector(n, c * b + s * a)
            .GetVector();
    }

    /// <summary>
    /// Rotates the basis vector with the given index in the rotation plane
    /// </summary>
    protected LinFloat64Vector4D RotateBasisVectorInPlane(int basisIndex)
    {
        var u = SourceVector;
        var n = PlaneUnitNormal;
        var a = u[basisIndex];
        var b = n[basisIndex];
        var c = AngleCos - 1d;
        var s = AngleSin;

        return LinFloat64Vector4DComposer
            .Create()
            .SetTerm(basisIndex, 1d)
            .AddVector(u, c * a - s * b)
            .AddVector(n, c * b + s * a)
            .GetVector();
    }

    /// <summary>
    /// Orthogonal projection of a vector on the rotation plane
    /// </summary>
    protected LinFloat64Vector4D ProjectInPlane(LinFloat64Vector4D vector)
    {
        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(SourceVector, vector.VectorDot(SourceVector))
            .AddVector(PlaneUnitNormal, vector.VectorDot(PlaneUnitNormal))
            .GetVector();
    }

    /// <summary>
    /// Rotated orthogonal projection of a vector on the rotation plane
    /// </summary>
    protected LinFloat64Vector4D RotateProjectionInPlane(LinFloat64Vector4D vector)
    {
        var a = vector.VectorDot(SourceVector);
        var b = vector.VectorDot(PlaneUnitNormal);

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(SourceVector, AngleCos * a - AngleSin * b)
            .AddVector(PlaneUnitNormal, AngleCos * b + AngleSin * a)
            .GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsIdentity()
    {
        return AngleCos > 0d && AngleSin.IsZero();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsNearIdentity(double tolerance = 1e-12d)
    {
        return AngleCos > 0d && AngleSin.IsNearZero(tolerance);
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
        // cos(θ/2) u + sin(θ/2) n, taking the larger of the two half-angle values
        // from a square root and the other one from sin(θ) = 2 sin(θ/2) cos(θ/2)
        double halfCos, halfSin;

        if (AngleCos >= 0d)
        {
            halfCos = (0.5d * (1d + AngleCos)).Sqrt();
            halfSin = 0.5d * AngleSin / halfCos;
        }
        else
        {
            halfSin = (0.5d * (1d - AngleCos)).Sqrt();
            halfCos = 0.5d * AngleSin / halfSin;
        }

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(SourceVector, halfCos)
            .AddVector(PlaneUnitNormal, halfSin)
            .GetVector();
    }

    /// <summary>
    /// Gets the hyperplane reflection pair.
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
    /// <param name="angle1">The first angle.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector4D GetRotatedSourceVector(ILinFloat64Angle angle1)
    {
        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(SourceVector, angle1.CosValue)
            .AddVector(PlaneUnitNormal, angle1.SinValue)
            .GetVector();
    }

    /// <summary>
    /// Gets the rotated source vector pair.
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result.</returns>
    public Pair<LinFloat64Vector4D> GetRotatedSourceVectorPair(ILinFloat64Angle angle1, ILinFloat64Angle angle2)
    {
        return new Pair<LinFloat64Vector4D>(
            GetRotatedSourceVector(angle1),
            GetRotatedSourceVector(angle2)
        );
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