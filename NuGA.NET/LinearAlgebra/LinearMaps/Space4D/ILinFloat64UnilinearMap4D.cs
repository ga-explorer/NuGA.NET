using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D;

/// <summary>
/// Defines the contract of a unilinear map 4-D.
/// </summary>
public interface ILinFloat64UnilinearMap4D :
    IFloat64LinearAlgebraElement
{
    /// <summary>
    /// Gets a value indicating whether swaps handedness.
    /// </summary>
    bool SwapsHandedness { get; }

    /// <summary>
    /// Determines whether this object is identity.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsIdentity();

    /// <summary>
    /// Determines whether this object is nearly identity, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsNearIdentity(double tolerance = 1e-12d);

    /// <summary>
    /// Gets the inverse map.
    /// </summary>
    /// <returns>The result.</returns>
    ILinFloat64UnilinearMap4D GetInverseMap();

    /// <summary>
    /// Maps the basis vector.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector4D MapBasisVector(int index);

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector);
}