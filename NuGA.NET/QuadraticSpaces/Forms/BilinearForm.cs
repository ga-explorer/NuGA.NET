using MathNet.Numerics.LinearAlgebra.Double;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;

namespace NuGA.NET.QuadraticSpaces.Forms;

using RealMatrix = Matrix<double>;
using RealVector = Vector<double>;

/// <summary>
/// A number b(x, y) = xᵀ·B·y for two vectors, linear in both, such as an inertia, a stiffness, a weight or a power.
/// <para>
/// A form belongs to a space, but its values do not depend on the metric. So it works in every space, including the degenerate ones of
/// PGA. The metric matters only for the conversions to operators and bivectors, and for the principal axes. The static class
/// <see cref="BilinearForm"/> creates it. The object cannot be changed.
/// </para>
/// </summary>
/// <remarks>
/// The methods whose result is a subspace or a bivector, such as Radical, OrthogonalComplement and ToBivector, are extension methods in
/// this namespace, with one version for each class of quadratic space.
/// </remarks>
/// <typeparam name="TSpace">The class of the space.</typeparam>
public sealed class BilinearForm<TSpace> where TSpace : QuadraticSpaceBase
{
    private (RealMatrix V, double[] S, double[] D)? _factors;
    private (int P, int Q, int R)? _signature;

    internal BilinearForm(TSpace space, RealMatrix matrix)
    {
        ArgumentNullException.ThrowIfNull(space);
        ArgumentNullException.ThrowIfNull(matrix);
        Matrix = DenseMatrix.OfMatrix(matrix);
        if (Matrix.RowCount != space.Dimensions || Matrix.ColumnCount != space.Dimensions || !Matrix.Values.All(double.IsFinite))
            throw new ArgumentException("Expected a finite square matrix of the dimension of the space.", nameof(matrix));

        Space = space;
    }

    /// <summary>The space.</summary>
    public TSpace Space { get; }

    internal DenseMatrix Matrix { get; }

    /// <summary>A copy of the matrix B, whose numbers are b(eᵢ, eⱼ).</summary>
    public RealMatrix GetMatrix() => Matrix.Clone();

    // --------------------------------------------------------------------------------------------------------- values

    /// <summary>The number b(x, y).</summary>
    public double Evaluate(RealVector x, RealVector y)
    {
        CheckVector(x);
        CheckVector(y);

        return x * (Matrix * y);
    }

    /// <summary>The number b(x, x). Only the symmetric part contributes.</summary>
    public double EvaluateQuadratic(RealVector x) => Evaluate(x, x);

    /// <summary>The matrix of all b(xᵢ, yⱼ) for the columns of two matrices.</summary>
    /// <param name="x">The vectors xᵢ.</param>
    /// <param name="y">The vectors yⱼ, or null for the same ones.</param>
    public RealMatrix EvaluateMany(RealMatrix x, RealMatrix? y = null)
    {
        ArgumentNullException.ThrowIfNull(x);
        if (x.RowCount != Space.Dimensions || (y ?? x).RowCount != Space.Dimensions)
            throw new ArgumentException("The columns must have the dimension of the space.");

        return x.TransposeThisAndMultiply(Matrix * (y ?? x));
    }

    private void CheckVector(RealVector x)
    {
        ArgumentNullException.ThrowIfNull(x);
        if (x.Count != Space.Dimensions) throw new ArgumentException("The vector must have the dimension of the space.");
    }

    // ----------------------------------------------------------------------------------------------------- arithmetic

    private BilinearForm<TSpace> With(RealMatrix matrix) => new(Space, matrix);

    private void Check(BilinearForm<TSpace> other)
    {
        ArgumentNullException.ThrowIfNull(other);
        OutermorphismCore.RequireSameMetric(Space, other.Space);
    }

    /// <summary>The sum of two forms.</summary>
    public static BilinearForm<TSpace> operator +(BilinearForm<TSpace> a, BilinearForm<TSpace> b)
    {
        a.Check(b);

        return a.With(a.Matrix + b.Matrix);
    }

    /// <summary>The difference of two forms.</summary>
    public static BilinearForm<TSpace> operator -(BilinearForm<TSpace> a, BilinearForm<TSpace> b)
    {
        a.Check(b);

        return a.With(a.Matrix - b.Matrix);
    }

    /// <summary>The form −b.</summary>
    public static BilinearForm<TSpace> operator -(BilinearForm<TSpace> a) => a.With(-a.Matrix);

    /// <summary>The form c·b.</summary>
    public static BilinearForm<TSpace> operator *(double factor, BilinearForm<TSpace> a) => a.With(factor * a.Matrix);

    /// <summary>The form c·b.</summary>
    public static BilinearForm<TSpace> operator *(BilinearForm<TSpace> a, double factor) => factor * a;

    /// <summary>The form b/c.</summary>
    public static BilinearForm<TSpace> operator /(BilinearForm<TSpace> a, double divisor) => a.With(a.Matrix / divisor);

    // ----------------------------------------------------------------------------------------------- parts and properties

    /// <summary>The form b(y, x).</summary>
    public BilinearForm<TSpace> Transpose() => With(Matrix.Transpose());

    /// <summary>The form (b(x, y) + b(y, x))/2.</summary>
    public BilinearForm<TSpace> SymmetricPart() => With(0.5 * (Matrix + Matrix.Transpose()));

    /// <summary>The form (b(x, y) − b(y, x))/2.</summary>
    public BilinearForm<TSpace> SkewPart() => With(0.5 * (Matrix - Matrix.Transpose()));

    private bool IsSmall(RealMatrix difference) => difference.FrobeniusNorm() <= Space.Tolerances.Geometric * Matrix.FrobeniusNorm();

    /// <summary>True if b(x, y) = b(y, x).</summary>
    public bool IsSymmetric() => IsSmall(Matrix - Matrix.Transpose());

    /// <summary>True if b(x, x) = 0.</summary>
    public bool IsSkew() => IsSmall(Matrix + Matrix.Transpose());

    /// <summary>The parts of D·B·D = U·diag(S)·Vᵀ, where the diagonal D brings all rows and columns to the size 1.</summary>
    private (RealMatrix V, double[] S, double[] D) Factors
    {
        get
        {
            if (_factors is null)
            {
                var d = Balance(Matrix);
                var svd = Scale(Matrix, d).SafeSvd();
                _factors = (svd.VT.Transpose(), svd.S.ToArray(), d);
            }

            return _factors.Value;
        }
    }

    /// <summary>The rank of the matrix B. It does not depend on the units of the coordinates.</summary>
    public int Rank => Factors.S.Count(s => s > Space.Tolerances.Rank * Factors.S[0]);

    /// <summary>True if there is a vector x ≠ 0 with b(x, y) = 0 for all y.</summary>
    public bool IsDegenerate => Rank < Space.Dimensions;

    /// <summary>An orthonormal basis of all x with b(y, x) = 0 for all y.</summary>
    internal RealMatrix RadicalBasis()
    {
        var ((v, _, d), n, rank) = (Factors, Space.Dimensions, Rank);

        return DenseMatrix.Create(n, n - rank, (i, j) => d[i] * v[i, rank + j]).QR(MathNet.Numerics.LinearAlgebra.Factorization.QRMethod.Thin).Q;
    }

    /// <summary>
    /// The numbers of positive, negative and zero squares of the symmetric part. They are the same in every basis.
    /// </summary>
    public (int P, int Q, int R) Signature
    {
        get
        {
            if (_signature is null)
            {
                RealMatrix s = 0.5 * (Matrix + Matrix.Transpose());
                var e = Scale(s, Balance(s)).Evd(Symmetricity.Symmetric).EigenValues.Select(x => x.Real).ToArray();
                var limit = Space.Tolerances.Rank * e.Max(Math.Abs);
                var (p, q) = (e.Count(x => x > limit), e.Count(x => x < -limit));
                _signature = (p, q, e.Length - p - q);
            }

            return _signature.Value;
        }
    }

    /// <summary>True if b(x, x) > 0 for all x ≠ 0.</summary>
    public bool IsPositiveDefinite() => Signature.P == Space.Dimensions;

    /// <summary>True if b(x, x) ≥ 0 for all x.</summary>
    public bool IsPositiveSemidefinite() => Signature.Q == 0;

    /// <summary>True if b(x, x) takes both signs.</summary>
    public bool IsIndefinite() => Signature is { P: > 0, Q: > 0 };

    private static RealMatrix Scale(RealMatrix a, double[] d) => a.MapIndexed((i, j, v) => d[i] * v * d[j], Zeros.AllowSkip);

    /// <summary>Powers of two d, so that the largest entries of the rows and columns of dᵢ·bᵢⱼ·dⱼ have about the size 1.</summary>
    private static double[] Balance(RealMatrix b)
    {
        var d = Enumerable.Repeat(1.0, b.RowCount).ToArray();
        for (var round = 0; round < 8; round++)
        {
            var a = Scale(b, d);
            var step = d.Select((_, i) =>
            {
                var size = Math.Max(a.Row(i).InfinityNorm(), a.Column(i).InfinityNorm());

                return size > 0.0 ? Math.ScaleB(1.0, (int)Math.Round(-0.5 * Math.Log2(size))) : 1.0;
            }).ToArray();
            if (step.All(s => s == 1.0)) break;
            for (var i = 0; i < d.Length; i++) d[i] *= step[i];
        }

        return d;
    }

    // ----------------------------------------------------------------------------------------------------------- maps

    /// <summary>The form b(f(x), f(y)) on the input space of a map f.</summary>
    public BilinearForm<TInSpace> PullBack<TInSpace>(Outermorphism<TInSpace, TSpace> map) where TInSpace : QuadraticSpaceBase
    {
        ArgumentNullException.ThrowIfNull(map);
        OutermorphismCore.RequireSameMetric(map.OutputSpace, Space);

        return new BilinearForm<TInSpace>(map.InputSpace, map.Matrix.TransposeThisAndMultiply(Matrix * map.Matrix));
    }

    /// <summary>
    /// The matrix of the method EvaluateBlades for the basis blades of a grade. They are in the order of ascending bit masks.
    /// </summary>
    /// <param name="grade">The grade.</param>
    public RealMatrix CompoundMatrix(int grade) => new Outermorphism<TSpace>(Space, Matrix).CompoundMatrix(grade);

    /// <summary>The operator f with b(x, y) = x·f(y).</summary>
    /// <exception cref="InvalidOperationException">The metric is degenerate, so the form belongs to no operator.</exception>
    public Outermorphism<TSpace> ToOperator()
        => Space.IsDegenerate
            ? throw new InvalidOperationException("The metric is degenerate, so the form belongs to no operator.")
            : new Outermorphism<TSpace>(Space, Space.MetricMatrixInverse * Matrix);

    /// <summary>The space with the symmetric part as its metric.</summary>
    public SylvesterQuadraticSpace ToQuadraticSpace() => SylvesterQuadraticSpace.Sylvester(0.5 * (Matrix + Matrix.Transpose()));

    // ------------------------------------------------------------------------------------------------- principal axes

    /// <summary>
    /// The solutions of b(x, v) = λ·m(x, v) for all x, where b is this symmetric form and m is the metric or a second form.
    /// </summary>
    /// <remarks>
    /// The form m must be symmetric and positive definite. For a stiffness b and a mass m, the vectors are the modes of the vibration and
    /// √λ are the angular frequencies.
    /// </remarks>
    /// <param name="relativeTo">The second form m, or null for the metric.</param>
    /// <exception cref="InvalidOperationException">This form is not symmetric, or m is not positive definite.</exception>
    public PrincipalAxes<TSpace> GetPrincipalAxes(BilinearForm<TSpace>? relativeTo = null)
    {
        if (!IsSymmetric()) throw new InvalidOperationException("Only a symmetric form has principal axes. Use SymmetricPart.");

        RealMatrix to, from;
        if (relativeTo is null)
        {
            (to, from) = OutermorphismCore.OrthonormalCoordinates(Space);
        }
        else
        {
            Check(relativeTo);
            if (!relativeTo.IsSymmetric() || !relativeTo.IsPositiveDefinite())
                throw new InvalidOperationException("The second form must be symmetric and positive definite.");

            var n = Space.Dimensions;
            RealMatrix m = 0.5 * (relativeTo.Matrix + relativeTo.Matrix.Transpose());
            var d = m.Diagonal().Select(x => 1.0 / Math.Sqrt(x)).ToArray();
            var lower = Scale(m, d).Cholesky().Factor.LowerTriangle();
            var inverse = lower.Solve(DenseMatrix.CreateIdentity(n));
            to = DenseMatrix.Create(n, n, (i, j) => lower[j, i] / d[j]);
            from = DenseMatrix.Create(n, n, (i, j) => d[i] * inverse[j, i]);
        }

        var a = from.TransposeThisAndMultiply(Matrix * from);
        var evd = (0.5 * (a + a.Transpose())).Evd(Symmetricity.Symmetric);
        var values = evd.EigenValues.Select(x => x.Real).ToArray();
        var order = Enumerable.Range(0, values.Length).OrderBy(i => values[i]).ToArray();
        var vectors = DenseMatrix.OfColumnVectors(order.Select(i => evd.EigenVectors.Column(i)));

        return new PrincipalAxes<TSpace>(Space, order.Select(i => values[i]).ToArray(), from * vectors, vectors.TransposeThisAndMultiply(to));
    }

    /// <summary>The nearest symmetric form whose principal values are not below a limit.</summary>
    /// <remarks>
    /// The principal values below the limit are raised to it. Distances are those of the metric or of the second form, as in
    /// <see cref="GetPrincipalAxes"/>. A form that is not symmetric first loses its skew part.
    /// </remarks>
    /// <param name="lowerLimit">The limit.</param>
    /// <param name="relativeTo">The second form, or null for the metric.</param>
    /// <exception cref="InvalidOperationException">The metric or the second form is not positive definite.</exception>
    public BilinearForm<TSpace> NearestPositive(double lowerLimit = 0.0, BilinearForm<TSpace>? relativeTo = null)
    {
        var axes = SymmetricPart().GetPrincipalAxes(relativeTo);

        return axes.ToForm(axes.Values.Select(x => Math.Max(x, lowerLimit)).ToArray());
    }

    /// <inheritdoc />
    public override string ToString() => $"BilinearForm({Space.GetType().Name}({Space.Dimensions}))";
}

/// <summary>
/// The principal values λ and axes v of a symmetric form, b(x, vᵢ) = λᵢ·m(x, vᵢ) with m(vᵢ, vⱼ) = δᵢⱼ. The extension method Subspace
/// returns the outer product of some axes.
/// </summary>
/// <typeparam name="TSpace">The class of the space.</typeparam>
public sealed class PrincipalAxes<TSpace> where TSpace : QuadraticSpaceBase
{
    private readonly RealMatrix _rows;

    internal PrincipalAxes(TSpace space, double[] values, RealMatrix vectors, RealMatrix rows) => (Space, Values, Vectors, _rows) = (space, values, vectors, rows);

    /// <summary>The space.</summary>
    public TSpace Space { get; }

    /// <summary>The numbers λ in ascending order.</summary>
    public IReadOnlyList<double> Values { get; }

    /// <summary>The axes, one in each column. Do not change its entries.</summary>
    public RealMatrix Vectors { get; }

    /// <summary>The form with the same axes and other values.</summary>
    /// <param name="values">One value for each axis, or null for the original form.</param>
    public BilinearForm<TSpace> ToForm(IReadOnlyList<double>? values = null)
    {
        var s = values ?? Values;
        if (s.Count != Values.Count) throw new ArgumentException("Expected one value for each axis.", nameof(values));
        var b = _rows.TransposeThisAndMultiply(DenseMatrix.OfDiagonalArray(s.ToArray()) * _rows);

        return new BilinearForm<TSpace>(Space, 0.5 * (b + b.Transpose()));
    }

    internal RealMatrix GetVectors(int first, int count)
        => count < 1 || first < 0 || first + count > Values.Count
            ? throw new ArgumentOutOfRangeException(nameof(count), "There are no such axes.")
            : Vectors.SubMatrix(0, Vectors.RowCount, first, count);
}

/// <summary>Creates bilinear forms, and applies them to blades.</summary>
public static class BilinearForm
{
    /// <summary>The form xᵀ·B·y.</summary>
    /// <param name="space">The space.</param>
    /// <param name="matrix">The matrix B, whose numbers are b(eᵢ, eⱼ).</param>
    public static BilinearForm<TSpace> FromMatrix<TSpace>(TSpace space, RealMatrix matrix) where TSpace : QuadraticSpaceBase => new(space, matrix);

    /// <summary>The inner product of a space.</summary>
    public static BilinearForm<TSpace> FromMetric<TSpace>(TSpace space) where TSpace : QuadraticSpaceBase => new(space, space.MetricMatrix);

    /// <summary>The form x·f(y). It is symmetric if f is self-adjoint.</summary>
    public static BilinearForm<TSpace> FromOperator<TSpace>(Outermorphism<TSpace> map) where TSpace : QuadraticSpaceBase
        => new(map.Space, map.Space.GetMetricWeightedColumnVectors(map.Matrix));

    /// <summary>The skew form x·(B·y) of a bivector B.</summary>
    public static BilinearForm<TSpace> FromBivector<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude> bivector)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => FromOperator(Outermorphism.FromBivector(bivector));

    /// <summary>
    /// The extension to blades of the same grade: the determinant of the numbers b(xᵢ, yⱼ) for x₁ ∧ … ∧ x_k and y₁ ∧ … ∧ y_k.
    /// </summary>
    /// <remarks>
    /// It is 0 for different grades. For the metric it is the scalar product of x with the reverse of y, so the value of two equal blades
    /// is the square of their volume.
    /// </remarks>
    public static double EvaluateBlades<TSpace, TSubspace, TBivector, TSimilitude>(
        this BilinearForm<TSpace> form, QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> x,
        QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> y)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        OutermorphismCore.RequireSameMetric(form.Space, x.BaseSpace);
        OutermorphismCore.RequireSameMetric(form.Space, y.BaseSpace);
        if (x.SubspaceDimensions != y.SubspaceDimensions) return 0.0;

        return x.Weight * y.Weight * (x.SubspaceDimensions == 0 ? 1.0 : form.EvaluateMany(x.BasisMatrix, y.BasisMatrix).Determinant());
    }

    internal static TSubspace Radical<TSpace, TSubspace, TBivector, TSimilitude>(BilinearForm<TSpace> form)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => form.IsDegenerate ? form.Space.Subspace(form.RadicalBasis(), 1.0, assumeOrthonormal: true) : form.Space.Scalar(1.0);

    internal static TSubspace OrthogonalComplement<TSpace, TSubspace, TBivector, TSimilitude>(
        BilinearForm<TSpace> form, QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> subspace)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        OutermorphismCore.RequireSameMetric(form.Space, subspace.BaseSpace);
        var rows = new DenseMatrix(form.Space.Dimensions, form.Space.Dimensions);
        if (subspace.SubspaceDimensions > 0) rows.SetSubMatrix(0, 0, subspace.BasisMatrix.TransposeThisAndMultiply(form.Matrix));

        return OutermorphismCore.Kernel<TSpace, TSpace, TSpace, TSubspace, TBivector, TSimilitude>(new Outermorphism<TSpace>(form.Space, rows), form.Space);
    }
}
