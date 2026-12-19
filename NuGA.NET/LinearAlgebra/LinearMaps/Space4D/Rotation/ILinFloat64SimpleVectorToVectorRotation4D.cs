using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Reflection;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Rotation;

/// <summary>
/// Defines the contract of a simple vector to vector rotation 4-D.
/// </summary>
public interface ILinFloat64SimpleVectorToVectorRotation4D :
    ILinFloat64UnilinearMap4D
{
    /// <summary>
    /// Gets the source vector.
    /// </summary>
    LinFloat64Vector4D SourceVector { get; }

    /// <summary>
    /// Gets the target orthogonal vector.
    /// </summary>
    LinFloat64Vector4D TargetOrthogonalVector { get; }

    /// <summary>
    /// Gets the target vector.
    /// </summary>
    LinFloat64Vector4D TargetVector { get; }

    /// <summary>
    /// Gets the angle cos.
    /// </summary>
    double AngleCos { get; }

    /// <summary>
    /// Gets the angle.
    /// </summary>
    LinFloat64PolarAngle Angle { get; }

    /// <summary>
    /// Gets the middle unit vector.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64Vector4D GetMiddleUnitVector();

    /// <summary>
    /// Gets the hyper plane reflection pair.
    /// </summary>
    /// <returns>The result.</returns>
    Pair<LinFloat64HyperPlaneNormalReflection4D> GetHyperPlaneReflectionPair();

    /// <summary>
    /// Gets the rotated source vector.
    /// </summary>
    /// <param name="angle1">The angle 1.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector4D GetRotatedSourceVector(ILinFloat64Angle angle1);

    /// <summary>
    /// Gets the rotated source vector pair.
    /// </summary>
    /// <param name="angle1">The angle 1.</param>
    /// <param name="angle2">The angle 2.</param>
    /// <returns>The result.</returns>
    Pair<LinFloat64Vector4D> GetRotatedSourceVectorPair(ILinFloat64Angle angle1, ILinFloat64Angle angle2);
}