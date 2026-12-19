using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Reflection;

/// <summary>
/// Base class of the orthogonal linear maps (M^T M = I) defined procedurally:
/// hyperplane reflections, rotations and their sequences. Despite the name it covers
/// both orientation preserving (rotations) and orientation reversing (reflections)
/// orthogonal maps; <see cref="LinFloat64UnilinearMapBase.SwapsHandedness"/> tells them apart.
/// </summary>
public abstract class LinFloat64ReflectionBase :
    LinFloat64UnilinearMapBase
{
    /// <summary>
    /// Always true: every map derived from this class is orthogonal.
    /// </summary>
    public sealed override bool IsReflection()
    {
        return true;
    }

    /// <summary>
    /// Always true: every map derived from this class is orthogonal.
    /// </summary>
    public sealed override bool IsNearReflection(double tolerance = Float64Utils.DefaultTolerance)
    {
        return true;
    }

    /// <summary>
    /// The inverse map, which for an orthogonal map is its transpose.
    /// </summary>
    public abstract LinFloat64ReflectionBase GetReflectionLinearMapInverse();

    /// <inheritdoc />
    public sealed override ILinFloat64UnilinearMap GetInverseMap()
    {
        return GetReflectionLinearMapInverse();
    }

    /// <summary>
    /// Expresses this orthogonal map as a sequence of hyperplane reflections.
    /// </summary>
    public abstract LinFloat64HyperPlaneNormalReflectionSequence ToHyperPlaneReflectionSequence();
}
