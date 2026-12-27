using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;

namespace NuGA.NET.QuadraticSpaces.Outermorphisms;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

public partial class Outermorphism<TInSpace, TOutSpace>
{
    private bool? _haveSameMetric;

    private bool? _isIsometry;

    private (bool IsKnown, double? Factor) _similarityFactor;

    private (double Mantissa, long Exponent)? _determinant;

    /// <summary>True if both spaces have the same dimension and metric matrix.</summary>
    internal bool HaveSameMetric => _haveSameMetric ??= OutermorphismCore.HaveSameMetric(InputSpace, OutputSpace);

    /// <summary>True if the map keeps all inner products, AᵀM_outA = M_in. The matrix need not be square.</summary>
    public bool IsIsometry() => _isIsometry ??= FindSquaredFactor(1.0) is not null;

    /// <summary>The number s &gt; 0 for which A/s keeps all inner products, or null if there is none.</summary>
    public double? GetSimilarityFactor()
    {
        if (!_similarityFactor.IsKnown)
            _similarityFactor = (true, FindSquaredFactor(null) is > 0.0 and var square ? Math.Sqrt(square) : null);

        return _similarityFactor.Factor;
    }

    /// <summary>True if the map keeps all inner products up to a common positive factor. The spaces can be different.</summary>
    public bool IsSimilarity() => GetSimilarityFactor() is not null;

    /// <summary>
    /// True if the map is invertible and both spaces are the same, which means that their metric matrices are equal.
    /// </summary>
    /// <remarks>
    /// This is an automorphism of the vector space. <see cref="IsSimilitude"/> and <see cref="IsIsometry"/> also test the inner
    /// products.
    /// </remarks>
    public bool IsAutomorphism() => HaveSameMetric && IsInvertible;

    /// <summary>True if there is a similitude with the same matrix, so that the method ToSimilitude works.</summary>
    public bool IsSimilitude() => HaveSameMetric && IsSimilarity() && IsInvertible;

    /// <summary>
    /// True for an isometry of a space with the determinant 1, which is a product of an even number of reflections.
    /// </summary>
    public bool IsRotation() => HaveSameMetric && IsIsometry() && IsInvertible && DeterminantParts.Mantissa > 0;

    /// <summary>True if the determinant is positive. The input and the output space need the same dimension.</summary>
    public bool IsOrientationPreserving() => IsInvertible && DeterminantParts.Mantissa > 0;

    /// <summary>True if every vector maps to 0.</summary>
    public bool IsZero() => Matrix.Values.All(x => x == 0.0);

    /// <summary>True if the map is x ↦ c·x between spaces with the same metric matrix.</summary>
    public bool IsScaling() => HaveSameMetric && IsMultipleOfIdentity(Matrix.Trace() / Matrix.RowCount);

    /// <summary>True if the map is x ↦ x between spaces with the same metric matrix.</summary>
    public bool IsIdentity() => HaveSameMetric && IsMultipleOfIdentity(1.0);

    private bool IsMultipleOfIdentity(double factor)
        => IsNear(Matrix - DenseMatrix.CreateDiagonal(Matrix.RowCount, Matrix.RowCount, factor), Math.Max(Math.Abs(factor), Matrix.Values.Max(Math.Abs)));

    private protected bool IsNear(RealMatrix difference, double size) => difference.FrobeniusNorm() <= InputSpace.Tolerances.Geometric * size;

    /// <summary>
    /// All properties of the map in one step. The single tests share their results, so this costs little more than one of them.
    /// </summary>
    public virtual OutermorphismKinds Classify()
        => If(IsZero(), OutermorphismKinds.Zero)
           | If(IsInjective, OutermorphismKinds.Injective)
           | If(IsSurjective, OutermorphismKinds.Surjective)
           | If(IsInvertible, OutermorphismKinds.Invertible)
           | If(IsAutomorphism(), OutermorphismKinds.Automorphism)
           | If(IsOrientationPreserving(), OutermorphismKinds.OrientationPreserving)
           | If(IsSimilarity(), OutermorphismKinds.Similarity)
           | If(IsIsometry(), OutermorphismKinds.Isometry)
           | If(IsSimilitude(), OutermorphismKinds.Similitude)
           | If(IsRotation(), OutermorphismKinds.Rotation)
           | If(IsScaling(), OutermorphismKinds.Scaling)
           | If(IsIdentity(), OutermorphismKinds.Identity);

    private protected static OutermorphismKinds If(bool condition, OutermorphismKinds kind) => condition ? kind : OutermorphismKinds.None;

    // ----------------------------------------------------------------------------------------------------- determinants

    private void RequireSquare()
    {
        if (Matrix.RowCount != Matrix.ColumnCount)
            throw new InvalidOperationException("Only a map between spaces of the same dimension has a determinant.");
    }

    /// <summary>The numbers m and e with det(A) = m·2ᵉ and 1 ≤ |m| &lt; 2, or m = 0.</summary>
    private (double Mantissa, long Exponent) DeterminantParts
    {
        get
        {
            if (_determinant is { } known) return known;
            RequireSquare();
            var (scaled, r, c) = OutermorphismCore.Equilibrate(Matrix);
            var data = DeterminantData.FromSquareMatrix(scaled, 0.0);
            var result = (data.Mantissa, data.Exponent + r.Sum() + c.Sum());
            _determinant = result;

            return result;
        }
    }

    /// <summary>The number with f(I) = det(f)·I′ for the pseudoscalars I and I′ of the coordinates of both spaces.</summary>
    /// <exception cref="InvalidOperationException">The spaces have different dimensions.</exception>
    public double Determinant() => Math.ScaleB(DeterminantParts.Mantissa, (int)Math.Clamp(DeterminantParts.Exponent, -5000, 5000));

    /// <summary>The sign of the determinant and the logarithm of its absolute value, which cannot overflow.</summary>
    /// <exception cref="InvalidOperationException">The spaces have different dimensions.</exception>
    public (int Sign, double LogAbs) SignAndLogDeterminant()
        => (Math.Sign(DeterminantParts.Mantissa), Math.Log(Math.Abs(DeterminantParts.Mantissa)) + DeterminantParts.Exponent * Math.Log(2));

    /// <summary>The map with the matrix adj(A), where A·adj(A) = det(A). It also exists for a singular map.</summary>
    /// <remarks>
    /// Its transpose maps the coefficients of a hyperplane, up to a factor, as <see cref="InverseTranspose"/> does.
    /// </remarks>
    /// <exception cref="InvalidOperationException">The spaces have different dimensions.</exception>
    public virtual Outermorphism<TOutSpace, TInSpace> Adjugate() => new(OutputSpace, InputSpace, AdjugateMatrix());

    private protected RealMatrix AdjugateMatrix()
    {
        RequireSquare();
        var (scaled, r, c) = OutermorphismCore.Equilibrate(Matrix);
        var adjugate = Calculus.CalculusMatrices.AdjugateAndDeterminant(scaled).Adjugate;
        var total = r.Sum() + c.Sum();

        return DenseMatrix.Create(c.Length, r.Length, (i, j) => Math.ScaleB(adjugate[i, j], total - c[i] - r[j]));
    }

    /// <summary>
    /// The factor of the metric volume of the whole input space. The method with a subspace as its argument gives the one of a length,
    /// an area, and so on.
    /// </summary>
    /// <exception cref="ArgumentException">The metric of the input space is degenerate.</exception>
    public double VolumeFactor() => OutermorphismCore.VolumeFactor(this, DenseMatrix.CreateIdentity(InputSpace.Dimensions));
}
