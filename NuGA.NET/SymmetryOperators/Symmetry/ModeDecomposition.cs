using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.SymmetryOperators.Symmetry;

using ComplexMatrix = Matrix<Complex>;
using RealMatrix = Matrix<double>;
using RealVector = Vector<double>;

/// <summary>All copies of one irreducible piece of a space with a symmetry.</summary>
/// <remarks>
/// An operator that commutes with the group is one small matrix on each mode. Its entries are real, complex or quaternions. A
/// quaternion x₀ + x₁i + x₂j + x₃k is the pair z₁ = x₀ + x₁i and z₂ = x₂ − x₃i, so that a matrix of quaternions becomes a complex
/// matrix with twice as many rows.
/// </remarks>
public sealed class Mode
{
    // The matrices of the left products with 1, i, j and k on ℝ⁴ = ℍ: the column of the entry in each row, and its sign.
    private static readonly int[][] UnitColumns = [[0, 1, 2, 3], [1, 0, 3, 2], [2, 3, 0, 1], [3, 2, 1, 0]];
    private static readonly int[][] UnitSigns = [[1, 1, 1, 1], [-1, 1, -1, 1], [-1, 1, 1, -1], [-1, -1, 1, 1]];

    internal Mode(IrreducibleType type, IReadOnlyList<RealMatrix> copies)
    {
        (Type, Copies) = (type, copies);
        Analysis = Enumerable.Range(0, Repetitions).Select(GetAnalysis).ToArray();
    }

    /// <summary>The numbers that commute with the group on one piece.</summary>
    public IrreducibleType Type { get; }

    /// <summary>
    /// An orthonormal basis for each copy of the piece, as columns. The group acts by the same matrix on each of them. For complex and
    /// quaternion modes the columns come in groups v, Iv or v, Iv, Jv, Kv.
    /// </summary>
    public IReadOnlyList<RealMatrix> Copies { get; }

    /// <summary>The number of copies of the irreducible piece.</summary>
    public int Multiplicity => Copies.Count;

    /// <summary>The real dimension of the irreducible piece.</summary>
    public int IrrepDimension => Copies[0].ColumnCount;

    /// <summary>The number of rows of <see cref="GetBlock"/>: the multiplicity, or twice as many for a quaternion mode.</summary>
    public int Size => Multiplicity * (Type == IrreducibleType.Quaternionic ? 2 : 1);

    /// <summary>How often an operator of the class repeats its block.</summary>
    public int Repetitions => IrrepDimension / (int)Type;

    /// <summary>The mode as a term of Theorem 1.</summary>
    public IsotypicComponent Component => new($"{Type.ToString().ToLowerInvariant()} mode", Type, IrrepDimension, Multiplicity);

    /// <summary>
    /// The matrices Uᵢ of the coordinates zᵢ = Uᵢ·x, one for each repetition. An operator of the class maps every zᵢ to B·zᵢ with the
    /// same block B. The matrices of a real mode are real.
    /// </summary>
    public IReadOnlyList<ComplexMatrix> Analysis { get; }

    /// <summary>The orthogonal projection onto the mode.</summary>
    public RealMatrix Projector => Copies.Select(c => c.TransposeAndMultiply(c)).Aggregate((a, b) => a + b);

    /// <summary>
    /// The real basis of each repetition. Operators of the class map its span to itself, and no smaller subspace exists.
    /// </summary>
    public IReadOnlyList<RealMatrix> RealBases => Analysis
        .Select(u => Type == IrreducibleType.Real ? u.Real().Transpose() : u.Real().Transpose().Append(u.Imaginary().Transpose())).ToArray();

    private ComplexMatrix GetAnalysis(int repetition)
    {
        var (k, n) = ((int)Type, Copies[0].RowCount);
        var first = repetition * k;

        return ComplexMatrix.Build.Dense(Size, n, (row, d) =>
        {
            var copy = Copies[row % Multiplicity];

            return Type switch
            {
                IrreducibleType.Real => copy[d, first],
                _ when row < Multiplicity => new Complex(copy[d, first], copy[d, first + 1]),
                _ => new Complex(copy[d, first + 2], -copy[d, first + 3])
            };
        });
    }

    /// <summary>The coordinates of a vector, with one column for each repetition.</summary>
    public ComplexMatrix GetCoordinates(RealVector vector)
    {
        var x = vector.ToComplex();

        return ComplexMatrix.Build.DenseOfColumnVectors(Analysis.Select(u => u * x));
    }

    /// <summary>The part of a vector in this mode, from its coordinates.</summary>
    public RealVector GetVector(ComplexMatrix coordinates)
        => Analysis.Select((u, i) => u.ConjugateTransposeThisAndMultiply(coordinates.Column(i)).Real()).Aggregate((a, b) => a + b);

    /// <summary>The matrices of the parts 1, i, j and k of the nearest operator of the class, as many as the type has.</summary>
    public IReadOnlyList<RealMatrix> GetCoefficients(RealMatrix matrix)
    {
        var (k, d, m) = ((int)Type, IrrepDimension, Multiplicity);
        var e = m == 1 ? Copies[0] : Copies.Skip(1).Aggregate(Copies[0], (a, b) => a.Append(b));
        var image = e.TransposeThisAndMultiply(matrix * e);

        return Enumerable.Range(0, k).Select(unit => (RealMatrix)DenseMatrix.Create(m, m, (a, b) =>
        {
            var sum = 0d;
            for (var r = 0; r < d; r += k)
                for (var s = 0; s < k; s++)
                    sum += UnitSigns[unit][s] * image[a * d + r + s, b * d + r + UnitColumns[unit][s]];

            return sum / d;
        })).ToArray();
    }

    /// <summary>The transfer block of the nearest operator of the class.</summary>
    public ComplexMatrix GetBlock(RealMatrix matrix) => GetBlock(GetCoefficients(matrix));

    /// <summary>The transfer block with the given parts 1, i, j and k.</summary>
    public ComplexMatrix GetBlock(IReadOnlyList<RealMatrix> coefficients)
    {
        if (coefficients.Count != (int)Type) throw new ArgumentException("The type of the mode needs another number of parts.");

        var (c, m) = (coefficients, Multiplicity);

        return ComplexMatrix.Build.Dense(Size, Size, (i, j) => (Type, i < m, j < m) switch
        {
            (IrreducibleType.Real, _, _) => c[0][i, j],
            (_, true, true) => new Complex(c[0][i, j], c[1][i, j]),
            (_, false, false) => new Complex(c[0][i - m, j - m], -c[1][i - m, j - m]),
            (_, false, true) => new Complex(c[2][i - m, j], -c[3][i - m, j]),
            _ => new Complex(-c[2][i, j - m], -c[3][i, j - m])
        });
    }

    /// <summary>The operator on the whole space with this block, and zero on the other modes.</summary>
    public RealMatrix GetOperator(ComplexMatrix block)
    {
        if (Type == IrreducibleType.Real)
            return Analysis.Select(u => u.Real()).Select(u => u.TransposeThisAndMultiply(block.Real() * u)).Aggregate((a, b) => a + b);

        return Analysis.Select(u =>
        {
            var image = block * u;

            return u.Real().TransposeThisAndMultiply(image.Real()) + u.Imaginary().TransposeThisAndMultiply(image.Imaginary());
        }).Aggregate((a, b) => a + b);
    }

    /// <inheritdoc />
    public override string ToString() => $"{Component.Label}: dimension {IrrepDimension}, multiplicity {Multiplicity}";
}

/// <summary>The modes of a symmetry group, computed numerically (Theorem 1).</summary>
/// <remarks>
/// It works for every <see cref="ISymmetryGroup"/>, also for your own <see cref="FiniteMatrixGroup"/>. The order of the modes depends
/// only on the group: small pieces first, and pieces on which the generators have large traces first. The bases inside a mode are not
/// unique.
/// </remarks>
public sealed class ModeDecomposition
{
    /// <summary>Computes the modes of a group.</summary>
    /// <exception cref="ArgumentException">The average of the group does not fit its generators.</exception>
    public ModeDecomposition(ISymmetryGroup group)
    {
        Group = group;
        var (n, random) = (group.Dimension, new Random(1));
        RealMatrix Next() => DenseMatrix.Create(n, n, (_, _) => 2 * random.NextDouble() - 1);

        // The eigenspaces of a random symmetric operator of the class are irreducible, because equal eigenvalues are unlikely.
        var best = (Pieces: new List<RealMatrix>(), Gap: 0d);
        for (var attempt = 0; attempt < 4; attempt++)
        {
            var a = Next();
            var (values, vectors) = Diagonalize(group.Average(a + a.Transpose()));
            var limit = 1e-9 * Math.Max(1, values.Max(Math.Abs));
            var cuts = Enumerable.Range(1, n - 1).Where(i => values[i] - values[i - 1] > limit).ToArray();
            var gap = cuts.Select(i => values[i] - values[i - 1]).DefaultIfEmpty(double.PositiveInfinity).Min();
            if (cuts.Length + 1 > best.Pieces.Count || cuts.Length + 1 == best.Pieces.Count && gap > best.Gap) best = (Cut(vectors, cuts), gap);
        }

        // The same operator with the eigenvalues 0, 1, 2, … has larger gaps, and so more accurate eigenspaces.
        var labeled = best.Pieces.Select((p, i) => i * p.TransposeAndMultiply(p)).Aggregate((a, b) => a + b);
        var ends = best.Pieces.Select(p => p.ColumnCount).ToArray();
        for (var i = 1; i < ends.Length; i++) ends[i] += ends[i - 1];
        var left = Cut(Diagonalize(group.Average(labeled)).Vectors, ends[..^1]);

        RealMatrix[] tests = [group.Average(Next()), group.Average(Next()), group.Average(Next())];
        var modes = new List<Mode>();
        while (left.Count > 0)
        {
            var (first, rest) = (left[0], new List<RealMatrix>());
            var copies = new List<RealMatrix> { first };
            foreach (var w in left.Skip(1))
            {
                var link = w.ColumnCount != first.ColumnCount ? null
                    : tests.Select(t => w.TransposeThisAndMultiply(t * first)).MaxBy(x => x.FrobeniusNorm());
                if (link is null || link.FrobeniusNorm() <= 1e-6 * Math.Sqrt(first.ColumnCount))
                {
                    rest.Add(w);
                    continue;
                }

                // A map between irreducible pieces that commutes with the group is a multiple of an orthogonal matrix.
                var svd = link.SafeSvd();
                copies.Add(w * (svd.U * svd.VT));
            }

            left = rest;
            modes.Add(Create(copies, tests));
        }

        modes.Sort((a, b) => Compare(GetOrder(a), GetOrder(b)));
        Modes = modes;
        var links = group.Generators.Select(g => (tests[0] * g - g * tests[0]).Enumerate().Max(Math.Abs)).DefaultIfEmpty(0).Max();
        if (GetDefect(tests[0]) > 1e-9 || links > 1e-9)
            throw new ArgumentException("The modes could not be separated. The average of the group does not fit its generators.");
    }

    /// <summary>The group.</summary>
    public ISymmetryGroup Group { get; }

    /// <summary>The modes.</summary>
    public IReadOnlyList<Mode> Modes { get; }

    /// <summary>The terms of Theorem 1, for <see cref="CommutantAnalysis.SchurPrediction"/>.</summary>
    public IReadOnlyList<IsotypicComponent> Components => Modes.Select(m => m.Component).ToArray();

    /// <summary>The dimension of the operator class, Σ m²·dim 𝔻.</summary>
    public int Dimension => Components.Sum(c => c.TransferDimension);

    /// <summary>The transfer block of each mode, for the nearest operator of the class.</summary>
    public IReadOnlyList<ComplexMatrix> GetBlocks(RealMatrix matrix) => Modes.Select(m => m.GetBlock(matrix)).ToArray();

    /// <summary>The operator of the class with these transfer blocks.</summary>
    public RealMatrix GetOperator(IEnumerable<ComplexMatrix> blocks)
        => Modes.Zip(blocks, (m, b) => m.GetOperator(b)).Aggregate((a, b) => a + b);

    /// <summary>
    /// The largest entry of a matrix minus its nearest operator of the class, relative to the largest entry of the matrix.
    /// </summary>
    public double GetDefect(RealMatrix matrix)
    {
        var size = matrix.Enumerate().Max(Math.Abs);

        return size > 0 ? (matrix - GetOperator(GetBlocks(matrix))).Enumerate().Max(Math.Abs) / size : 0;
    }

    private static (double[] Values, RealMatrix Vectors) Diagonalize(RealMatrix a)
    {
        var evd = (0.5 * (a + a.Transpose())).Evd(Symmetricity.Symmetric);
        var values = evd.EigenValues.Select(x => x.Real).ToArray();
        var order = Enumerable.Range(0, values.Length).OrderBy(i => values[i]).ToArray();

        return (order.Select(i => values[i]).ToArray(), DenseMatrix.OfColumns(order.Select(i => evd.EigenVectors.Column(i))));
    }

    private static List<RealMatrix> Cut(RealMatrix columns, int[] cuts)
    {
        int[] starts = [0, .. cuts, columns.ColumnCount];

        return Enumerable.Range(0, starts.Length - 1).Select(i => columns.SubMatrix(0, columns.RowCount, starts[i], starts[i + 1] - starts[i])).ToList();
    }

    private Mode Create(List<RealMatrix> copies, RealMatrix[] tests)
    {
        var first = copies[0];
        var d = first.ColumnCount;
        var units = new List<RealMatrix>();
        foreach (var t in tests)
        {
            var x = first.TransposeThisAndMultiply((t - t.Transpose()) * first);
            foreach (var u in units) x -= u * (Inner(u, x) / d);
            var size = x.FrobeniusNorm() / Math.Sqrt(d);
            if (size > 1e-6) units.Add(x / size);
        }

        if (units.Count == 0) return new Mode(IrreducibleType.Real, copies);

        var (i, one) = (units[0], (RealMatrix)DenseMatrix.CreateIdentity(d));
        if (units.Count == 1)
        {
            // The sign of i: the first generator that turns the piece turns it from v to Iv.
            var turn = Group.Generators.Select(g => Inner(i, first.TransposeThisAndMultiply(g * first))).FirstOrDefault(a => Math.Abs(a) > 1e-9 * d);
            if (turn < 0) i = -i;
        }

        RealMatrix[] family = units.Count == 1 ? [one, i] : [one, i, units[1], i * units[1]];
        var columns = new List<RealVector>();
        while (columns.Count < d)
        {
            var left = one;
            if (columns.Count > 0)
            {
                var used = DenseMatrix.OfColumns(columns);
                left = one - used.TransposeAndMultiply(used);
            }

            var v = left.Column(Enumerable.Range(0, d).MaxBy(j => left[j, j]));
            v /= v.L2Norm();
            columns.AddRange(family.Select(f => f * v));
        }

        var basis = DenseMatrix.OfColumns(columns);

        return new Mode(units.Count == 1 ? IrreducibleType.Complex : IrreducibleType.Quaternionic, copies.Select(w => w * basis).ToArray());
    }

    private static double Inner(RealMatrix a, RealMatrix b) => LinearAlgebraKernels.FrobeniusInner(a, b);

    private double[] GetOrder(Mode mode)
    {
        var (first, d) = (mode.Copies[0], mode.IrrepDimension);
        var actions = Group.Generators.Select(g => first.TransposeThisAndMultiply(g * first)).ToArray();
        var turns = actions.Select(a => mode.Type != IrreducibleType.Complex ? 0 : Enumerable.Range(0, d / 2).Sum(i => a[2 * i + 1, 2 * i]));

        return [d, .. actions.Select(a => -a.Trace()).Concat(turns.Select(t => -t)).Select(x => Math.Round(x, 6))];
    }

    private static int Compare(double[] a, double[] b)
    {
        for (var i = 0; i < a.Length; i++)
            if (a[i].CompareTo(b[i]) is not 0 and var sign) return sign;

        return 0;
    }
}
