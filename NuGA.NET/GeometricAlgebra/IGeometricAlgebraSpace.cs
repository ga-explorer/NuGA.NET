namespace NuGA.NET.GeometricAlgebra;

/// <summary>
/// Defines the members of a geometric algebra space.
/// </summary>
public interface IGeometricAlgebraSpace
{
    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    uint VSpaceDimensions { get; }

    /// <summary>
    /// Gets the GA space dimensions.
    /// </summary>
    ulong GaSpaceDimensions { get; }

    /// <summary>
    /// Gets the max basis blade id.
    /// </summary>
    ulong MaxBasisBladeId { get; }

    /// <summary>
    /// Gets the grades count.
    /// </summary>
    uint GradesCount { get; }

    /// <summary>
    /// Gets the grades.
    /// </summary>
    IEnumerable<uint> Grades { get; }
}