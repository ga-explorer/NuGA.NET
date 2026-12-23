namespace NuGA.NET.Matrices;

/// <summary>
/// Represents the detected properties of a matrix.
/// </summary>
[Flags]
public enum MatrixProperties
{
    None = 0,
    Symmetric = 1 << 0,
    SkewSymmetric = 1 << 1,
    Hermitian = 1 << 2,
    SkewHermitian = 1 << 3,
    Orthogonal = 1 << 4,
    Unitary = 1 << 5,
    Normal = 1 << 6,
    Diagonal = 1 << 7,
    UpperTriangular = 1 << 8,
    LowerTriangular = 1 << 9,
    Triangular = UpperTriangular | LowerTriangular,
    Positive = 1 << 10,
    Negative = 1 << 11,
    NonNegative = 1 << 12,
    Stochastic = 1 << 13,
    DoublyStochastic = 1 << 14,
    Nilpotent = 1 << 15,
    Idempotent = 1 << 16,
    Involutory = 1 << 17,
    EssentiallyNonnegative = 1 << 18,
    IntensityMatrix = 1 << 19
}