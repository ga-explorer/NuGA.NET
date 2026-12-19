using System.Collections.Immutable;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra;

/// <summary>
/// Defines the members of a linear combination.
/// </summary>
public interface IXGaLinearCombination
{
    /// <summary>
    /// Gets a value indicating whether this object is empty.
    /// </summary>
    bool IsEmpty { get; }

    /// <summary>
    /// Determines whether this object is output scalar.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    bool IsOutputScalar();

    /// <summary>
    /// Determines whether this object is output vector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    bool IsOutputVector();
    
    /// <summary>
    /// Determines whether this object is output bivector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    bool IsOutputBivector();
    
    /// <summary>
    /// Determines whether this object is output k-vector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    bool IsOutputKVector();

    /// <summary>
    /// Determines whether this object is output k-vector.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    bool IsOutputKVector(int grade);

    /// <summary>
    /// Gets the input basis blade IDs.
    /// </summary>
    /// <returns>The input basis blade IDs.</returns>
    ImmutableSortedSet<IndexSet> GetInputBasisBladeIDs();

    /// <summary>
    /// Gets the output basis blade IDs.
    /// </summary>
    /// <returns>The output basis blade IDs.</returns>
    ImmutableSortedSet<IndexSet> GetOutputBasisBladeIDs();

    /// <summary>
    /// Gets the input basis blade grades.
    /// </summary>
    /// <returns>The input basis blade grades.</returns>
    IndexSet GetInputBasisBladeGrades();

    /// <summary>
    /// Gets the output basis blade grades.
    /// </summary>
    /// <returns>The output basis blade grades.</returns>
    IndexSet GetOutputBasisBladeGrades();
}