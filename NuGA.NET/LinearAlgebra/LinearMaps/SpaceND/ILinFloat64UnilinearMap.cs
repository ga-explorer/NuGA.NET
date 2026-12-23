using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;

/// <summary>
/// The contract of every N-D linear map over <see cref="double"/> (matrices, rotations,
/// reflections, scalings and their sequences): mapping basis vectors and vectors, structural
/// predicates, inversion, and conversion to sparse or dense matrices.
/// </summary>
/// <remarks>
/// Implementations must agree with the matrix whose column j is <c>MapBasisVector(j)</c>:
/// <c>MapVector</c> is that matrix times the vector, <c>SwapsHandedness</c> is det &lt; 0,
/// <c>IsReflection</c>/<c>IsNearReflection</c> mean orthogonal (MᵀM = I, either determinant
/// sign), and <c>GetInverseMap</c> is the matrix inverse. Most implementations derive from
/// <see cref="LinFloat64UnilinearMapBase"/>, which supplies these defaults.
/// </remarks>
public interface ILinFloat64UnilinearMap :
    IFloat64LinearAlgebraElement
{
    /// <summary>
    /// Gets a value indicating whether this map swaps the handedness (its determinant is negative).
    /// </summary>
    bool SwapsHandedness { get; }

    /// <summary>
    /// Determines whether this object is the identity.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsIdentity();

    /// <summary>
    /// Determines whether this object is reflection.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsReflection();

    /// <summary>
    /// Determines whether this object is nearly identity, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsNearIdentity(double tolerance = 1e-12d);

    /// <summary>
    /// Determines whether this object is nearly reflection, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsNearReflection(double tolerance = 1e-12d);

    /// <summary>
    /// Gets the inverse map.
    /// </summary>
    /// <returns>The result.</returns>
    ILinFloat64UnilinearMap GetInverseMap();

    /// <summary>
    /// Maps the basis vector.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector MapBasisVector(int index);

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector MapVector(LinFloat64Vector vector);

    /// <summary>
    /// Gets the mapped basis vectors.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    IEnumerable<KeyValuePair<int, LinFloat64Vector>> GetMappedBasisVectors(int vSpaceDimensions);

    /// <summary>
    /// Converts this object to an array.
    /// </summary>
    /// <param name="rowCount">The row count.</param>
    /// <param name="colCount">The col count.</param>
    /// <returns>The result.</returns>
    Matrix<double> ToArray(int rowCount, int colCount);

    /// <summary>
    /// Converts this object to a matrix.
    /// </summary>
    /// <param name="rowCount">The row count.</param>
    /// <param name="colCount">The col count.</param>
    /// <returns>The result.</returns>
    Matrix<double> ToMatrix(int rowCount, int colCount);

    /// <summary>
    /// Converts this object to a unilinear map.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    LinFloat64UnilinearMap ToUnilinearMap(int vSpaceDimensions);
}