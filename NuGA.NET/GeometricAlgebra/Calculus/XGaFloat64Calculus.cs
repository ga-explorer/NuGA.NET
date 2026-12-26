using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Calculus;

using JetFunction = Func<XGaFloat64MultivectorJet, XGaFloat64MultivectorJet>;
using ScalarJetFunction = Func<XGaFloat64MultivectorJet, Float64ScalarJet>;

/// <summary>Which side of the function the reciprocal blades of a multivector derivative stand on.</summary>
public enum DerivativeSide
{
    /// <summary>∂F = Σ a^J (a_J ∗ ∂F).</summary>
    Left,

    /// <summary>Ḟ∂̇ = Σ (a_J ∗ ∂F) a^J.</summary>
    Right
}

/// <summary>Which metric defines the reciprocal vectors of a derivative.</summary>
public enum DerivativePairing
{
    /// <summary>The metric of the algebra. A degenerate metric has no reciprocal vectors.</summary>
    Metric,

    /// <summary>The Euclidean metric. All products still use the metric of the algebra.</summary>
    Euclidean
}

/// <summary>The matrix of a differential. Entry (i, j) is the coefficient of output blade i in the derivative along input blade j.</summary>
public sealed record XGaFloat64Jacobian(Matrix<double> Matrix, IReadOnlyList<IndexSet> OutputBlades, IReadOnlyList<IndexSet> InputBlades);

/// <summary>Derivatives of functions of multivectors.</summary>
/// <remarks>
/// The definitions are those of Hestenes and Sobczyk, Clifford Algebra to Geometric Calculus, chapter 2, and of Hitzer,
/// Multivector Differential Calculus (2002). A ∗ B is the scalar part of AB. The derivatives are exact up to rounding.
/// <para>
/// A derivative depends on the space in which the variable can move. The processors have no fixed number of dimensions, so
/// the operators that sum over a basis need it. Either give the number of dimensions n, or give the vectors of the
/// subspace of the variable.
/// </para>
/// </remarks>
public static class XGaFloat64Calculus
{
    private const int MaxBlades = 1 << 14;

    private static JetFunction Lift(ScalarJetFunction f)
        => x => XGaFloat64MultivectorJet.FromScalar(x.Processor, f(x));

    // ------------------------------------------------------------------------------------------------- differentials

    /// <summary>A ∗ ∂F(X), the derivative of F at X in the direction A.</summary>
    public static XGaFloat64Multivector Differential(JetFunction f, XGaFloat64Multivector x, XGaFloat64Multivector a)
        => f(XGaFloat64MultivectorJet.Variable(x, a)).Derivative();

    /// <summary>A ∗ ∂φ(X), the derivative of a function with real values.</summary>
    public static double Differential(ScalarJetFunction f, XGaFloat64Multivector x, XGaFloat64Multivector a)
        => f(XGaFloat64MultivectorJet.Variable(x, a)).Derivative();

    /// <summary>The derivative of a function of several multivectors, along one direction for each of them.</summary>
    public static XGaFloat64Multivector Differential(
        Func<IReadOnlyList<XGaFloat64MultivectorJet>, XGaFloat64MultivectorJet> f,
        IReadOnlyList<XGaFloat64Multivector> x,
        IReadOnlyList<XGaFloat64Multivector> a)
    {
        if (x.Count != a.Count)
            throw new ArgumentException("Each argument needs a direction.");

        return f(x.Zip(a, (v, d) => XGaFloat64MultivectorJet.Variable(v, d)).ToArray()).Derivative();
    }

    /// <summary>The value and the differential from one evaluation of F.</summary>
    public static (XGaFloat64Multivector Value, XGaFloat64Multivector Differential) ValueAndDifferential(
        JetFunction f, XGaFloat64Multivector x, XGaFloat64Multivector a)
    {
        var result = f(XGaFloat64MultivectorJet.Variable(x, a));

        return (result.Value, result.Derivative());
    }

    /// <summary>(A ∗ ∂)^order F(X), the derivative of the given order along one direction.</summary>
    public static XGaFloat64Multivector HigherDifferential(JetFunction f, XGaFloat64Multivector x, XGaFloat64Multivector a, int order)
        => f(XGaFloat64MultivectorJet.Variable(x, a, order)).Derivative(order);

    /// <summary>(A ∗ ∂)^order φ(X) for a function with real values.</summary>
    public static double HigherDifferential(ScalarJetFunction f, XGaFloat64Multivector x, XGaFloat64Multivector a, int order)
        => f(XGaFloat64MultivectorJet.Variable(x, a, order)).Derivative(order);

    /// <summary>A₁∗∂ A₂∗∂ … F(X) for different directions. The order of the directions does not matter.</summary>
    public static XGaFloat64Multivector MixedDifferential(JetFunction f, XGaFloat64Multivector x, params XGaFloat64Multivector[] directions)
    {
        var truncation = JetTruncation.Multilinear(directions.Length);
        var c = new XGaFloat64Multivector[truncation.Size];
        Array.Fill(c, x.Processor.ScalarZero);
        c[0] = x;
        for (var i = 0; i < directions.Length; i++) c[1 << i] = directions[i];

        return f(new XGaFloat64MultivectorJet(truncation, c)).Derivative(truncation.Size - 1);
    }

    // ------------------------------------------------------------------------------------- bases and reciprocal blades

    /// <summary>The basis vectors of a space with n dimensions.</summary>
    private static XGaFloat64Vector[] BasisVectors(XGaFloat64Processor processor, int n)
        => Enumerable.Range(0, n).Select(i => processor.VectorTerm(i)).ToArray();

    private static DenseMatrix GramMatrix(IReadOnlyList<XGaFloat64Vector> frame, DerivativePairing pairing)
        => DenseMatrix.Create(frame.Count, frame.Count, (i, j) =>
            pairing == DerivativePairing.Euclidean ? frame[i].ESp(frame[j]) : frame[i].Sp(frame[j]));

    /// <summary>
    /// An orthogonal frame of the same space. The reciprocal vectors of a frame with a nearly singular Gram matrix are nearly
    /// parallel, and their outer products lose digits. A sum over a basis does not depend on the choice of the basis.
    /// </summary>
    private static IReadOnlyList<XGaFloat64Vector> OrthogonalFrame(IReadOnlyList<XGaFloat64Vector> frame, DerivativePairing pairing)
    {
        var gram = GramMatrix(frame, pairing);
        if (gram.EnumerateIndexed().All(e => e.Item1 == e.Item2 || e.Item3 == 0)) return frame;
        var axes = gram.Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric).EigenVectors;

        return Enumerable.Range(0, frame.Count).Select(j => frame
            .Select((v, i) => v.Times(axes[i, j])).Aggregate((a, b) => a.Add(b))).ToArray();
    }

    private static XGaFloat64Vector[] ReciprocalVectors(IReadOnlyList<XGaFloat64Vector> frame, DerivativePairing pairing)
    {
        var k = frame.Count;
        if (k == 0) return [];
        var gram = GramMatrix(frame, pairing);
        var s = gram.Svd().S;
        if (!(s[k - 1] > 1e-12 * s[0]))
            throw new InvalidOperationException(
                "The derivative needs reciprocal vectors, which a degenerate metric does not have. Use Differential or " +
                "Jacobian, or DerivativePairing.Euclidean.");

        var inverse = gram.Inverse();

        return Enumerable.Range(0, k).Select(i =>
        {
            var v = frame[0].Processor.VectorZero;
            for (var j = 0; j < k; j++)
                if (inverse[i, j] != 0)
                    v = v.Add(frame[j].Times(inverse[i, j]));

            return v;
        }).ToArray();
    }

    private static IEnumerable<int[]> Combinations(int n, int k)
    {
        var c = Enumerable.Range(0, k).ToArray();
        if (k > n) yield break;
        while (true)
        {
            yield return (int[])c.Clone();
            var i = k - 1;
            while (i >= 0 && c[i] == n - k + i) i--;
            if (i < 0) yield break;
            c[i]++;
            for (var j = i + 1; j < k; j++) c[j] = c[j - 1] + 1;
        }
    }

    /// <summary>
    /// The basis blades a_J of the space of a multivector variable, each with its reciprocal blade a^J, so that a^J ∗ a_K
    /// is 1 for J = K and 0 otherwise.
    /// </summary>
    /// <param name="frame">Independent vectors that span the space of the variable.</param>
    /// <param name="grades">The grades of the variable, or null for all grades.</param>
    /// <param name="pairing">The metric of the reciprocal vectors.</param>
    public static IReadOnlyList<(XGaFloat64KVector Blade, XGaFloat64KVector Reciprocal)> BasisAndReciprocals(
        IReadOnlyList<XGaFloat64Vector> frame,
        IEnumerable<int>? grades = null,
        DerivativePairing pairing = DerivativePairing.Metric)
    {
        if (frame.Count == 0)
            throw new ArgumentException("The frame needs at least one vector.", nameof(frame));

        var reciprocal = ReciprocalVectors(frame, pairing);
        var result = new List<(XGaFloat64KVector, XGaFloat64KVector)>();
        foreach (var k in grades?.Distinct().Order().ToArray() ?? Enumerable.Range(0, frame.Count + 1))
        {
            if (k < 0 || k > frame.Count)
                throw new ArgumentOutOfRangeException(nameof(grades), $"There is no grade {k} in dimension {frame.Count}.");

            foreach (var index in Combinations(frame.Count, k))
            {
                XGaFloat64KVector low = frame[0].Processor.ScalarOne;
                XGaFloat64KVector up = low;
                foreach (var i in index)
                {
                    low = low.Op((XGaFloat64KVector)frame[i]);
                    up = reciprocal[i].Op(up);
                }

                result.Add((low, up));
                if (result.Count > MaxBlades)
                    throw new ArgumentException($"The variable has more than {MaxBlades} components. Restrict its grades.");
            }
        }

        return result;
    }

    private static XGaFloat64Multivector SumOverBasis(
        JetFunction f, XGaFloat64Multivector x, IReadOnlyList<XGaFloat64Vector> frame, IEnumerable<int>? grades,
        DerivativePairing pairing, Func<XGaFloat64KVector, XGaFloat64Multivector, XGaFloat64Multivector> term)
    {
        var basis = BasisAndReciprocals(frame.Count == 0 ? frame : OrthogonalFrame(frame, pairing), grades, pairing);
        var result = f(XGaFloat64MultivectorJet.FromDirections(x, basis.Select(b => b.Blade)));
        XGaFloat64Multivector sum = x.Processor.ScalarZero;
        for (var i = 0; i < basis.Count; i++)
        {
            var d = result.Derivative(i + 1);
            if (!d.IsZero) sum = sum.Add(term(basis[i].Reciprocal, d));
        }

        return sum;
    }

    // --------------------------------------------------------------------------------------- the multivector derivative

    /// <summary>The multivector derivative ∂F(X) = Σ a^J (a_J ∗ ∂F) for a variable in the space of n basis vectors.</summary>
    /// <param name="f">The function.</param>
    /// <param name="x">The point X.</param>
    /// <param name="n">The number of dimensions of the space of the variable.</param>
    /// <param name="grades">The grades of the variable, or null for all grades. One grade k gives the derivative by a k-vector.</param>
    /// <param name="side">The side of the reciprocal blades.</param>
    /// <param name="pairing">The metric of the reciprocal vectors.</param>
    /// <exception cref="InvalidOperationException">The metric is degenerate, so it has no reciprocal vectors.</exception>
    public static XGaFloat64Multivector Derivative(
        JetFunction f, XGaFloat64Multivector x, int n, IEnumerable<int>? grades = null,
        DerivativeSide side = DerivativeSide.Left, DerivativePairing pairing = DerivativePairing.Metric)
        => Derivative(f, x, BasisVectors(x.Processor, n), grades, side, pairing);

    /// <summary>The multivector derivative ∂φ(X) of a function with real values.</summary>
    public static XGaFloat64Multivector Derivative(
        ScalarJetFunction f, XGaFloat64Multivector x, int n, IEnumerable<int>? grades = null,
        DerivativeSide side = DerivativeSide.Left, DerivativePairing pairing = DerivativePairing.Metric)
        => Derivative(Lift(f), x, n, grades, side, pairing);

    /// <summary>The multivector derivative for a variable in the subspace of the given independent vectors.</summary>
    public static XGaFloat64Multivector Derivative(
        JetFunction f, XGaFloat64Multivector x, IReadOnlyList<XGaFloat64Vector> frame, IEnumerable<int>? grades = null,
        DerivativeSide side = DerivativeSide.Left, DerivativePairing pairing = DerivativePairing.Metric)
        => SumOverBasis(f, x, frame, grades, pairing, (up, d) =>
            side == DerivativeSide.Left ? ((XGaFloat64Multivector)up).Gp(d) : d.Gp((XGaFloat64Multivector)up));

    /// <summary>The adjoint F̄(B) = ∂F ∗ B of the differential, for which B ∗ F(A) = F̄(B) ∗ A.</summary>
    public static XGaFloat64Multivector Adjoint(
        JetFunction f, XGaFloat64Multivector x, XGaFloat64Multivector b, int n, IEnumerable<int>? grades = null,
        DerivativePairing pairing = DerivativePairing.Metric)
        => SumOverBasis(f, x, BasisVectors(x.Processor, n), grades, pairing, (up, d) => up.Times(d.Sp(b)));

    /// <summary>∂φ(x) of a function with real values and a vector variable.</summary>
    public static XGaFloat64Vector Gradient(
        ScalarJetFunction f, XGaFloat64Vector x, int n, DerivativePairing pairing = DerivativePairing.Metric)
        => Derivative(Lift(f), x, n, [1], DerivativeSide.Left, pairing).GetVectorPart();

    /// <summary>The vector derivative ∂F(x).</summary>
    public static XGaFloat64Multivector VectorDerivative(
        JetFunction f, XGaFloat64Vector x, int n, DerivativePairing pairing = DerivativePairing.Metric)
        => Derivative(f, x, n, [1], DerivativeSide.Left, pairing);

    /// <summary>∂·F(x), by the left contraction. It lowers every grade by one.</summary>
    public static XGaFloat64Multivector Divergence(
        JetFunction f, XGaFloat64Vector x, int n, DerivativePairing pairing = DerivativePairing.Metric)
        => SumOverBasis(f, x, BasisVectors(x.Processor, n), [1], pairing, (up, d) => ((XGaFloat64Multivector)up).Lcp(d));

    /// <summary>∂∧F(x). It raises every grade by one.</summary>
    public static XGaFloat64Multivector Curl(
        JetFunction f, XGaFloat64Vector x, int n, DerivativePairing pairing = DerivativePairing.Metric)
        => SumOverBasis(f, x, BasisVectors(x.Processor, n), [1], pairing, (up, d) => ((XGaFloat64Multivector)up).Op(d));

    /// <summary>∂²F(x) for a vector variable. It keeps the grades of F.</summary>
    public static XGaFloat64Multivector Laplacian(
        JetFunction f, XGaFloat64Vector x, int n, DerivativePairing pairing = DerivativePairing.Metric)
    {
        // The basis vectors of a processor are orthogonal, so only second derivatives along one direction are left.
        XGaFloat64Multivector sum = x.Processor.ScalarZero;
        foreach (var e in BasisVectors(x.Processor, n))
        {
            var square = pairing == DerivativePairing.Euclidean ? 1 : e.Sp((XGaFloat64Multivector)e);
            if (square == 0)
                throw new InvalidOperationException(
                    "The Laplacian needs reciprocal vectors, which a degenerate metric does not have. " +
                    "Use DerivativePairing.Euclidean.");

            sum = sum.Add(HigherDifferential(f, x, e, 2).Times(1 / square));
        }

        return sum;
    }

    /// <summary>∂²φ(x) of a function with real values.</summary>
    public static double Laplacian(
        ScalarJetFunction f, XGaFloat64Vector x, int n, DerivativePairing pairing = DerivativePairing.Metric)
        => Laplacian(Lift(f), x, n, pairing).Scalar();

    /// <summary>
    /// (1/r!) ∂_r ∧ … ∧ ∂_1 F(a_1, …, a_r) of a function of r vectors. For F = L(a_1 ∧ … ∧ a_r) with a linear L, this is
    /// the derivative of L by an r-vector. The cost grows as n^r.
    /// </summary>
    public static XGaFloat64Multivector SimplicialDerivative(
        Func<IReadOnlyList<XGaFloat64MultivectorJet>, XGaFloat64MultivectorJet> f,
        IReadOnlyList<XGaFloat64Vector> vectors, int n, DerivativePairing pairing = DerivativePairing.Metric)
    {
        var r = vectors.Count;
        if (r == 0)
            throw new ArgumentException("The function needs at least one vector.", nameof(vectors));

        var processor = vectors[0].Processor;
        var frame = BasisVectors(processor, n);
        var reciprocal = ReciprocalVectors(frame, pairing);
        var truncation = JetTruncation.Multilinear(r);
        XGaFloat64Multivector sum = processor.ScalarZero;
        var index = new int[r];
        var factorial = Enumerable.Range(1, r).Aggregate(1d, (p, i) => p * i);
        while (true)
        {
            if (index.Distinct().Count() == r) // the outer product of equal reciprocal vectors is zero
            {
                XGaFloat64Multivector up = processor.ScalarOne;
                var jets = new XGaFloat64MultivectorJet[r];
                for (var i = 0; i < r; i++)
                {
                    var c = new XGaFloat64Multivector[truncation.Size];
                    Array.Fill(c, processor.ScalarZero);
                    c[0] = vectors[i];
                    c[1 << i] = frame[index[i]];
                    jets[i] = new XGaFloat64MultivectorJet(truncation, c);
                    up = ((XGaFloat64Multivector)reciprocal[index[i]]).Op(up);
                }

                sum = sum.Add(up.Gp(f(jets).Derivative(truncation.Size - 1)));
            }

            var j = r - 1;
            while (j >= 0 && ++index[j] == n) index[j--] = 0;
            if (j < 0) return sum.Divide(factorial);
        }
    }

    /// <summary>The matrix of the differential in the basis blades. It exists for every metric.</summary>
    /// <param name="f">The function.</param>
    /// <param name="x">The point X.</param>
    /// <param name="n">The number of dimensions.</param>
    /// <param name="grades">The grades of the variable, or null for all grades.</param>
    /// <param name="outputGrades">The grades of the result, or null for all grades.</param>
    public static XGaFloat64Jacobian Jacobian(
        JetFunction f, XGaFloat64Multivector x, int n, IEnumerable<int>? grades = null, IEnumerable<int>? outputGrades = null)
    {
        IndexSet[] Blades(IEnumerable<int>? ks)
            => (ks?.Distinct().Order() ?? Enumerable.Range(0, n + 1))
                .SelectMany(k => Combinations(n, k)).Select(c => IndexSet.Create(c, true)).ToArray();

        var inputs = Blades(grades);
        if (inputs.Length > MaxBlades)
            throw new ArgumentException($"The variable has more than {MaxBlades} components. Restrict its grades.");

        var outputs = Blades(outputGrades);
        var position = outputs.Select((b, i) => (b, i)).ToDictionary(p => p.b, p => p.i);
        var result = f(XGaFloat64MultivectorJet.FromDirections(
            x, inputs.Select(b => (XGaFloat64Multivector)x.Processor.KVectorTerm(b, 1))));

        var matrix = new DenseMatrix(outputs.Length, inputs.Length);
        for (var j = 0; j < inputs.Length; j++)
            foreach (var (blade, value) in result.Derivative(j + 1).IdScalarPairs)
                if (position.TryGetValue(blade, out var i))
                    matrix[i, j] = value;
                else if (outputGrades is null)
                    throw new ArgumentException($"The result has the blade {blade} outside dimension {n}.");

        return new XGaFloat64Jacobian(matrix, outputs, inputs);
    }

    // --------------------------------------------------------------------------------------------------- linear maps

    /// <summary>V X̂ V⁻¹ (V X V⁻¹ for an even V), where both the versor and the multivector have derivatives.</summary>
    public static XGaFloat64MultivectorJet VersorMap(XGaFloat64MultivectorJet versor, XGaFloat64MultivectorJet x)
    {
        var isOdd = !versor.Value.GetOddPart().IsZero;
        if (isOdd && !versor.Value.GetEvenPart().IsZero)
            throw new ArgumentException("A versor is even or odd.", nameof(versor));

        return versor.Gp(isOdd ? x.GradeInvolution() : x).Gp(versor.VersorInverse());
    }

    /// <summary>
    /// The outermorphism that maps the basis vector i to images[i], applied to x. This differentiates with respect to the
    /// linear map as well.
    /// </summary>
    public static XGaFloat64MultivectorJet OutermorphismMap(IReadOnlyList<XGaFloat64MultivectorJet> images, XGaFloat64MultivectorJet x)
    {
        var cache = new Dictionary<IndexSet, XGaFloat64MultivectorJet>();

        XGaFloat64MultivectorJet Image(IndexSet blade)
        {
            if (cache.TryGetValue(blade, out var image)) return image;
            var indices = blade.ToArray();
            image = images[indices[^1]];
            if (indices.Length > 1) image = Image(IndexSet.Create(indices[..^1], true)).Op(image);

            return cache[blade] = image;
        }

        var sum = x * 0d;
        foreach (var blade in x.Coefficients.SelectMany(c => c.Ids).Distinct())
        {
            var indices = blade.ToArray();
            if (indices.Length > 0 && indices[^1] >= images.Count)
                throw new ArgumentException("x uses basis vectors without an image.", nameof(images));

            sum = indices.Length == 0 ? sum + x.Scalar() : sum + Image(blade) * x[indices];
        }

        return sum;
    }
}
