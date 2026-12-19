using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Scaling;

/// <summary>
/// This class represents the most basic kind of linear operations:
/// scaling by a factor along a given unit direction u, x -> x + (f - 1)(x . u) u.
/// </summary>
public abstract class LinFloat64DirectionalScalingLinearMap :
    LinFloat64UnilinearMapBase,
    ILinFloat64DirectionalScalingLinearMap
{
    /// <summary>
    /// True if the scaling factor is negative (the determinant of the map is the
    /// scaling factor).
    /// </summary>
    public sealed override bool SwapsHandedness
        => ScalingFactor < 0;

    /// <summary>
    /// The scaling factor f applied along <see cref="ScalingVector"/>.
    /// </summary>
    public abstract double ScalingFactor { get; }

    /// <summary>
    /// The unit vector u defining the scaling direction.
    /// </summary>
    public abstract LinFloat64Vector ScalingVector { get; }

    /// <summary>
    /// True if the scaling factor is exactly 1.
    /// </summary>
    public sealed override bool IsIdentity()
    {
        return ScalingFactor.IsOne();
    }

    /// <summary>
    /// True if the scaling factor is 1 within the given tolerance.
    /// </summary>
    public sealed override bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        return ScalingFactor.IsNearOne(tolerance);
    }

    /// <summary>
    /// True if the map is orthogonal, i.e. the scaling factor is +1 or -1 (in the
    /// latter case the map is the reflection in the hyperplane normal to u).
    /// </summary>
    public sealed override bool IsNearReflection(double tolerance = Float64Utils.DefaultTolerance)
    {
        return ScalingFactor.Abs().IsNearOne(tolerance);
    }

    /// <summary>
    /// The inverse scaling (factor 1 / f along the same direction).
    /// </summary>
    public abstract ILinFloat64DirectionalScalingLinearMap GetDirectionalScalingInverse();

    /// <summary>
    /// Converts this map into the equivalent <see cref="LinFloat64VectorDirectionalScaling"/>.
    /// </summary>
    public abstract LinFloat64VectorDirectionalScaling ToVectorDirectionalScaling();

    /// <inheritdoc />
    public sealed override ILinFloat64UnilinearMap GetInverseMap()
    {
        return GetDirectionalScalingInverse();
    }
}
