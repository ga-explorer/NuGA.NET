namespace NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;

/// <summary>
/// Defines the contract of a k vector 3-D.
/// </summary>
public interface ILinFloat64KVector3D :
    ILinFloat64Multivector3D
{
    /// <summary>
    /// Gets the grade.
    /// </summary>
    int Grade { get; }
}