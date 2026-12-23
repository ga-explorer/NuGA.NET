using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;

namespace NuGA.NET.LinearAlgebra.LinearMaps.Space4D.Reflection;

/// <summary>
/// The abstract base of all reflection 4-D implementations.
/// </summary>
public abstract class LinFloat64ReflectionBase4D :
    ILinFloat64UnilinearMap4D
{
    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 4;

    /// <summary>
    /// Gets a value indicating whether this map swaps the handedness (its determinant is negative).
    /// </summary>
    public abstract bool SwapsHandedness { get; }

    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public abstract bool IsValid();

    /// <summary>
    /// Determines whether this object is the identity.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public abstract bool IsIdentity();

    /// <summary>
    /// Determines whether this object is nearly identity, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public abstract bool IsNearIdentity(double tolerance = 1e-12d);

    /// <summary>
    /// Maps the basis vector.
    /// </summary>
    /// <param name="basisIndex">The basis index.</param>
    /// <returns>The result.</returns>
    public abstract LinFloat64Vector4D MapBasisVector(int basisIndex);

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public abstract LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector);

    /// <summary>
    /// Gets the reflection linear map inverse.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64ReflectionBase4D GetReflectionLinearMapInverse();


    /// <summary>
    /// Gets the inverse map.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64UnilinearMap4D GetInverseMap()
    {
        return GetReflectionLinearMapInverse();
    }

    /// <summary>
    /// Converts this object to a hyper plane reflection sequence.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64HyperPlaneNormalReflectionSequence4D ToHyperPlaneReflectionSequence();
}