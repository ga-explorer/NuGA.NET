using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Calculus.Integration;

using RealMatrix = Matrix<double>;

/// <summary>An integral with an estimate of its error.</summary>
/// <param name="Value">The integral.</param>
/// <param name="Error">
/// The estimated error. It compares every piece with its parts, so it is usually much larger than the real error.
/// </param>
/// <param name="Evaluations">The number of points at which the function was evaluated.</param>
/// <param name="HasConverged">Whether the estimated error is within the tolerance.</param>
public sealed record IntegralEstimate<T>(T Value, double Error, int Evaluations, bool HasConverged);

/// <summary>The limits of an adaptive integral.</summary>
public sealed record AdaptiveIntegrationOptions
{
    /// <summary>The largest estimated error, relative to the size of the integral.</summary>
    public double RelativeTolerance { get; init; } = 1e-10;

    /// <summary>The largest estimated error for an integral near zero.</summary>
    public double AbsoluteTolerance { get; init; } = 1e-14;

    /// <summary>The number of Gauss nodes for every coordinate of a piece.</summary>
    public int Order { get; init; } = 8;

    /// <summary>The number of evaluations after which the pieces are not cut again.</summary>
    public int MaxEvaluations { get; init; } = 200_000;
}

/// <summary>
/// A sum of oriented pieces of the same dimension: points, curves, surfaces or solids in the vectors of a geometric algebra.
/// </summary>
/// <remarks>
/// The domains can be added, subtracted and reversed with + and −. A minus sign reverses the orientation. The order of the parameters
/// of a piece gives its orientation, and <see cref="GetBoundary"/> has the orientation of Stokes' theorem.
/// <para>
/// In the methods, <c>order</c> is the number of Gauss nodes for every coordinate, or one number for each of them. A periodic
/// coordinate gets four times as many nodes at equal distances. Without an order there are 8 nodes.
/// </para>
/// </remarks>
public sealed class XGaFloat64IntegrationDomain
{
    private const int DefaultOrder = 8;

    private readonly IntegrationCell[] _cells;

    private XGaFloat64IntegrationDomain(IEnumerable<IntegrationCell> cells)
    {
        _cells = cells.ToArray();
        if (_cells.Length == 0)
            throw new ArgumentException("A domain needs at least one piece.");

        var first = _cells[0];
        if (_cells.Any(c => c.Dimension != first.Dimension || c.VSpaceDimensions != first.VSpaceDimensions
                                                           || !c.Processor.HasSameSignature(first.Processor)))
            throw new ArgumentException("The pieces of a domain have the same dimension and the same algebra.");
    }

    internal static XGaFloat64Vector RequireVector(XGaFloat64Multivector x)
    {
        var v = x.GetVectorPart();

        return x.Subtract(v).IsZero ? v : throw new ArgumentException("The points of a domain are vectors.");
    }

    // ------------------------------------------------------------------------------------------------------ factories

    /// <summary>The points f(u₁, …, u_m) for coordinates between the given bounds.</summary>
    /// <param name="processor">The geometric algebra.</param>
    /// <param name="vSpaceDimensions">The number of dimensions n of the space.</param>
    /// <param name="f">The parametrisation. Its argument holds the m coordinates.</param>
    /// <param name="bounds">The first and the last value of every coordinate.</param>
    /// <param name="periodic">
    /// Which coordinates close on themselves, as an angle does. They have no boundary. The default is none.
    /// </param>
    /// <param name="isSimplex">Whether to keep only the points with Σ (uᵢ − aᵢ)/(bᵢ − aᵢ) ≤ 1.</param>
    public static XGaFloat64IntegrationDomain FromParametrization(
        XGaFloat64Processor processor, int vSpaceDimensions, Func<IReadOnlyList<Float64ScalarJet>, XGaFloat64MultivectorJet> f,
        IReadOnlyList<(double Start, double End)> bounds, IReadOnlyList<bool>? periodic = null, bool isSimplex = false)
    {
        var m = bounds.Count;
        var flags = periodic?.ToArray() ?? new bool[m];
        if (m == 0 || flags.Length != m || bounds.Any(b => !double.IsFinite(b.Start) || !double.IsFinite(b.End)))
            throw new ArgumentException("Expected two finite bounds for each coordinate, and one periodic flag for each.");

        if (isSimplex && flags.Any(p => p))
            throw new ArgumentException("A simplex has no periodic coordinates.", nameof(periodic));

        var edges = bounds.Select((b, i) =>
        {
            var e = new double[m];
            e[i] = b.End - b.Start;

            return e;
        }).ToArray();

        return new XGaFloat64IntegrationDomain([
            new MappedCell(processor, vSpaceDimensions, f, bounds.Select(b => b.Start).ToArray(), edges, 1, isSimplex, flags)
        ]);
    }

    /// <summary>The curve f(t) from start to end.</summary>
    public static XGaFloat64IntegrationDomain Curve(
        XGaFloat64Processor processor, int vSpaceDimensions, Func<Float64ScalarJet, XGaFloat64MultivectorJet> f, double start, double end,
        bool isPeriodic = false)
        => FromParametrization(processor, vSpaceDimensions, u => f(u[0]), [(start, end)], [isPeriodic]);

    /// <summary>The point, segment, triangle, tetrahedron … with the given corners, in this order.</summary>
    public static XGaFloat64IntegrationDomain Simplex(int vSpaceDimensions, params XGaFloat64Vector[] corners)
        => new([new SimplexCell(corners[0].Processor, corners.Select(c => ToArray(c, vSpaceDimensions)).ToArray(), 1)]);

    /// <summary>The segments from each point to the next one.</summary>
    public static XGaFloat64IntegrationDomain Polyline(int vSpaceDimensions, IReadOnlyList<XGaFloat64Vector> points, bool isClosed = false)
    {
        if (points.Count < 2)
            throw new ArgumentException("A polyline needs at least two points.", nameof(points));

        var x = points.Select(p => ToArray(p, vSpaceDimensions)).ToArray();

        return new XGaFloat64IntegrationDomain(Enumerable.Range(0, isClosed ? x.Length : x.Length - 1)
            .Select(i => new SimplexCell(points[0].Processor, [x[i], x[(i + 1) % x.Length]], 1)));
    }

    /// <summary>The parallelepiped with the given corner and edges, such as a rectangle or a brick.</summary>
    public static XGaFloat64IntegrationDomain Box(int vSpaceDimensions, XGaFloat64Vector corner, params XGaFloat64Vector[] edges)
        => FromParametrization(corner.Processor, vSpaceDimensions,
            u => u.Select((c, i) => XGaFloat64MultivectorJet.FromScalar(edges[i], c)).Aggregate((a, b) => a + b) + corner,
            edges.Select(_ => (0d, 1d)).ToArray());

    /// <summary>
    /// A mesh of segments, triangles or tetrahedra. The order of the corners of an element gives its orientation.
    /// </summary>
    /// <param name="processor">The geometric algebra.</param>
    /// <param name="points">The coordinates of the points, one array for each.</param>
    /// <param name="simplices">The numbers of the corners of each element.</param>
    public static XGaFloat64IntegrationDomain Mesh(
        XGaFloat64Processor processor, IReadOnlyList<double[]> points, IEnumerable<IReadOnlyList<int>> simplices)
    {
        if (points.Count == 0 || points.Any(p => p.Length != points[0].Length || p.Any(c => !double.IsFinite(c))))
            throw new ArgumentException("Expected the same number of finite coordinates for each point.", nameof(points));

        return new XGaFloat64IntegrationDomain(simplices.Select(s =>
        {
            if (s.Count == 0 || s.Distinct().Count() != s.Count || s.Any(i => i < 0 || i >= points.Count))
                throw new ArgumentException($"({string.Join(", ", s)}) is not a list of different numbers of points.", nameof(simplices));

            return new SimplexCell(processor, s.Select(i => points[i]).ToArray(), 1);
        }));
    }

    // ----------------------------------------------------------------------------------------------------- properties

    /// <summary>The geometric algebra.</summary>
    public XGaFloat64Processor Processor => _cells[0].Processor;

    /// <summary>The number of dimensions of the space that contains the domain.</summary>
    public int VSpaceDimensions => _cells[0].VSpaceDimensions;

    /// <summary>0 for points, 1 for curves, 2 for surfaces and 3 for solids.</summary>
    public int Dimension => _cells[0].Dimension;

    /// <summary>The number of pieces.</summary>
    public int Count => _cells.Length;

    /// <summary>Both domains together.</summary>
    public static XGaFloat64IntegrationDomain operator +(XGaFloat64IntegrationDomain a, XGaFloat64IntegrationDomain b)
        => new(a._cells.Concat(b._cells));

    /// <summary>The domain with the opposite orientation.</summary>
    public static XGaFloat64IntegrationDomain operator -(XGaFloat64IntegrationDomain a) => new(a._cells.Select(c => c.WithSign(-c.Sign)));

    /// <summary>The first domain and the second one with the opposite orientation.</summary>
    public static XGaFloat64IntegrationDomain operator -(XGaFloat64IntegrationDomain a, XGaFloat64IntegrationDomain b) => a + -b;

    /// <summary>
    /// The oriented boundary, or null if the domain has none. Elements of a mesh lose the faces that they share.
    /// </summary>
    public XGaFloat64IntegrationDomain? GetBoundary()
    {
        if (Dimension == 0) return null;
        var faces = new List<IntegrationCell>();
        var shared = new Dictionary<string, (double Count, SimplexCell Face, double Parity)>();
        var keys = new List<string>();
        foreach (var face in _cells.SelectMany(c => c.GetFaces()))
        {
            if (face is not SimplexCell simplex)
            {
                faces.Add(face);
                continue;
            }

            // Faces with the same corners in space are the same, also if they come from different meshes.
            var names = simplex.Corners.Select(c => string.Join(',', c.Select(x => BitConverter.DoubleToInt64Bits(x + 0.0)))).ToArray();
            var order = Enumerable.Range(0, names.Length).OrderBy(i => names[i], StringComparer.Ordinal).ToArray();
            var inversions = 0;
            for (var i = 0; i < order.Length; i++)
                for (var j = i + 1; j < order.Length; j++)
                    if (order[i] > order[j]) inversions++;

            var parity = inversions % 2 == 0 ? 1d : -1d;
            var key = string.Join(';', order.Select(i => names[i]));
            if (!shared.TryGetValue(key, out var entry))
            {
                entry = (0, simplex, parity);
                keys.Add(key);
            }

            shared[key] = entry with { Count = entry.Count + face.Sign * parity };
        }

        foreach (var (count, face, parity) in keys.Select(k => shared[k]))
            faces.AddRange(Enumerable.Repeat(face.WithSign(Math.Sign(count) * parity), (int)Math.Round(Math.Abs(count))));

        return faces.Count == 0 ? null : new XGaFloat64IntegrationDomain(faces);
    }

    /// <summary>
    /// All segments from a point to this domain. The cone of a closed surface with outward orientation is the solid inside: parts that
    /// the segments cover twice have opposite signs, so the apex can be anywhere.
    /// </summary>
    /// <remarks>The boundary of the cone of D is D minus the cone of the boundary of D.</remarks>
    public XGaFloat64IntegrationDomain GetCone(XGaFloat64Vector apex)
    {
        var p = ToArray(apex, VSpaceDimensions);

        return new XGaFloat64IntegrationDomain(_cells.Select(IntegrationCell (c) =>
        {
            if (c is SimplexCell simplex) return new SimplexCell(c.Processor, [p, .. simplex.Corners], c.Sign);
            var cell = (MappedCell)c;
            if (cell.IsSimplex)
                throw new NotSupportedException("The cone of a curved simplex is not available. Use a box of parameters.");

            var first = new double[cell.Start.Length + 1];
            first[0] = 1;

            return new MappedCell(c.Processor, c.VSpaceDimensions,
                u => (cell.Map(u.Skip(1).ToArray()) - apex) * u[0] + apex, [0, .. cell.Start],
                [first, .. cell.Edges.Select(e => (double[])[0, .. e])], c.Sign, false, [false, .. cell.Periodic]);
        }));
    }

    // ------------------------------------------------------------------------------------------------------ integrals

    /// <summary>∫ f(x) |dX|, the integral of a field of numbers with the length, area or volume.</summary>
    /// <remarks>
    /// The size of a piece is always positive, so the orientation does not matter. For the boundary points of a curve, use
    /// <see cref="IntegrateDirected(Func{XGaFloat64Vector, XGaFloat64KVector, double}, int[])"/>.
    /// </remarks>
    public double Integrate(Func<XGaFloat64Vector, double> f, params int[] order)
        => Sum((x, blade) => f(x) * blade.Magnitude(), Numbers, order);

    /// <summary>∫ F(x) |dX|, the integral of a field of multivectors with the length, area or volume.</summary>
    public XGaFloat64Multivector Integrate(Func<XGaFloat64Vector, XGaFloat64Multivector> f, params int[] order)
        => Sum((x, blade) => f(x).Times(blade.Magnitude()), Multivectors, order);

    /// <summary>∫ f(x, dX) of a function that is linear in the directed measure dX, a blade of the tangent space.</summary>
    /// <remarks>
    /// An example is (x, dx) => F(x).Sp(dx) for the work of a force. The fundamental theorem says that the integral of f(x, dS) over the
    /// boundary is the integral of Σ ∂ᵢ f(x, eⁱ ⌋ dX) over the domain, where ∂ᵢ does not act on dX. For points, dX is the sign of
    /// the point.
    /// </remarks>
    public double IntegrateDirected(Func<XGaFloat64Vector, XGaFloat64KVector, double> f, params int[] order) => Sum(f, Numbers, order);

    /// <summary>∫ F(x, dX) of a function with multivectors as values, such as (x, dS) => dS.Gp(F(x)).</summary>
    public XGaFloat64Multivector IntegrateDirected(
        Func<XGaFloat64Vector, XGaFloat64KVector, XGaFloat64Multivector> f, params int[] order)
        => Sum(f, Multivectors, order);

    /// <summary>
    /// ∫ f(x) |dX| with pieces that are cut until the estimated error is within the tolerance. Use it for functions that change fast in
    /// a small region or that are not smooth.
    /// </summary>
    public IntegralEstimate<double> IntegrateAdaptive(Func<XGaFloat64Vector, double> f, AdaptiveIntegrationOptions? options = null)
        => Refine((x, blade) => f(x) * blade.Magnitude(), Numbers, options ?? new AdaptiveIntegrationOptions());

    /// <summary>∫ F(x) |dX| for multivectors, with pieces that are cut until the estimated error is within the tolerance.</summary>
    public IntegralEstimate<XGaFloat64Multivector> IntegrateAdaptive(
        Func<XGaFloat64Vector, XGaFloat64Multivector> f, AdaptiveIntegrationOptions? options = null)
        => Refine((x, blade) => f(x).Times(blade.Magnitude()), Multivectors, options ?? new AdaptiveIntegrationOptions());

    /// <summary>∫ f(x, dX) with pieces that are cut until the estimated error is within the tolerance.</summary>
    public IntegralEstimate<double> IntegrateDirectedAdaptive(
        Func<XGaFloat64Vector, XGaFloat64KVector, double> f, AdaptiveIntegrationOptions? options = null)
        => Refine(f, Numbers, options ?? new AdaptiveIntegrationOptions());

    /// <summary>∫ F(x, dX) for multivectors, with pieces that are cut until the estimated error is within the tolerance.</summary>
    public IntegralEstimate<XGaFloat64Multivector> IntegrateDirectedAdaptive(
        Func<XGaFloat64Vector, XGaFloat64KVector, XGaFloat64Multivector> f, AdaptiveIntegrationOptions? options = null)
        => Refine(f, Multivectors, options ?? new AdaptiveIntegrationOptions());

    // ----------------------------------------------------------------------------------------------- sizes and moments

    /// <summary>The length, area or volume. For points it is their number.</summary>
    public double GetMeasure(params int[] order) => Integrate(_ => 1d, order);

    /// <summary>
    /// ∫ dX. For a plane area it is the area times the unit bivector of the plane, and for a closed surface it is zero.
    /// </summary>
    public XGaFloat64KVector GetDirectedMeasure(params int[] order)
        => IntegrateDirected((_, blade) => (XGaFloat64Multivector)blade, order).GetKVectorPart(Dimension);

    /// <summary>The mass, the centroid and the second moments.</summary>
    /// <param name="density">The density as a function of the position, or null for the density 1.</param>
    /// <param name="isSigned">
    /// Whether the volume of the pieces with the opposite orientation is negative, as the cone of a closed surface needs it. The domain
    /// must then have the dimension of the space.
    /// </param>
    /// <param name="order">The number of Gauss nodes.</param>
    public XGaFloat64Moments GetMoments(Func<XGaFloat64Vector, double>? density = null, bool isSigned = false, params int[] order)
    {
        var n = VSpaceDimensions;
        if (isSigned && Dimension != n)
            throw new InvalidOperationException("Signed moments need a domain with the dimension of the space.");

        if (density is null && Dimension > 0 && _cells.All(c => c is SimplexCell)) return GetMeshMoments(isSigned);
        var top = Enumerable.Range(0, n).ToArray();
        var total = Sum((x, blade) =>
        {
            var w = isSigned ? blade.Scalar(top) : blade.Magnitude();
            if (density is not null) w *= density(x);
            double[] v = [.. ToArray(x, n), 1];

            return (RealMatrix)DenseMatrix.Create(n + 1, n + 1, (i, j) => w * v[i] * v[j]);
        }, Matrices, order);

        return new XGaFloat64Moments(Processor, total);
    }

    private XGaFloat64Moments GetMeshMoments(bool isSigned)
    {
        // ∫ x xᵀ over a simplex with the corners vᵢ and the size V is V (Σ vᵢ vᵢᵀ + s sᵀ) / ((m + 1)(m + 2)) with s = Σ vᵢ.
        var (n, m) = (VSpaceDimensions, Dimension);
        var total = new DenseMatrix(n + 1, n + 1);
        foreach (var cell in _cells.Cast<SimplexCell>())
        {
            var size = cell.GetSize(isSigned) / ((m + 1) * (m + 2));
            var rows = cell.Corners.Select(c => (double[])[.. c, 1]).ToList();
            rows.Add(Enumerable.Range(0, n + 1).Select(i => rows.Sum(r => r[i])).ToArray());
            foreach (var r in rows)
                for (var i = 0; i <= n; i++)
                    for (var j = 0; j <= n; j++)
                        total[i, j] += size * r[i] * r[j];
        }

        return new XGaFloat64Moments(Processor, total);
    }

    // ----------------------------------------------------------------------------------------------------- summation

    /// <summary>The operations of the values that a domain can integrate.</summary>
    private sealed record Values<T>(Func<T, T, T> Add, Func<T, double, T> Scale, Func<T, double> Size);

    private static readonly Values<double> Numbers = new((a, b) => a + b, (a, s) => a * s, Math.Abs);

    private static readonly Values<XGaFloat64Multivector> Multivectors = new((a, b) => a.Add(b), (a, s) => a.Times(s), a => a.EMagnitude());

    private static readonly Values<RealMatrix> Matrices = new((a, b) => a + b, (a, s) => a * s, a => a.FrobeniusNorm());

    private static double[] ToArray(XGaFloat64Vector v, int n) => Enumerable.Range(0, n).Select(v.GetTermScalarByIndex).ToArray();

    private static (T Value, int Count) Integrate<T>(
        IntegrationCell cell, Func<XGaFloat64Vector, XGaFloat64KVector, T> f, Values<T> values, IReadOnlyList<int> order)
    {
        T? sum = default;
        var count = 0;
        foreach (var (x, blade, w) in cell.GetNodes(order.Count == 0 ? [DefaultOrder] : order))
        {
            var v = values.Scale(f(x, blade), w);
            sum = count++ == 0 ? v : values.Add(sum!, v);
        }

        return (sum!, count);
    }

    private T Sum<T>(Func<XGaFloat64Vector, XGaFloat64KVector, T> f, Values<T> values, IReadOnlyList<int> order)
        => _cells.Select(c => Integrate(c, f, values, order).Value).Aggregate(values.Add);

    private IntegralEstimate<T> Refine<T>(
        Func<XGaFloat64Vector, XGaFloat64KVector, T> f, Values<T> values, AdaptiveIntegrationOptions options)
    {
        int[] order = [options.Order];
        if (Dimension == 0) return new IntegralEstimate<T>(Sum(f, values, order), 0, Count, true);
        var groups = new PriorityQueue<(double Error, T Value, (IntegrationCell Cell, T Value)[] Parts), double>();
        var evaluations = 0;

        void Cut(IntegrationCell cell, T value)
        {
            var parts = cell.Split().Select(c =>
            {
                var (v, count) = Integrate(c, f, values, order);
                evaluations += count;

                return (Cell: c, Value: v);
            }).ToArray();
            var sum = parts.Select(p => p.Value).Aggregate(values.Add);
            var error = values.Size(values.Add(sum, values.Scale(value, -1)));
            if (!double.IsFinite(error))
                throw new ArithmeticException("The function has values that are not finite.");

            groups.Enqueue((error, sum, parts), -error);
        }

        foreach (var cell in _cells)
        {
            var (value, count) = Integrate(cell, f, values, order);
            evaluations += count;
            Cut(cell, value);
        }

        while (true)
        {
            var value = groups.UnorderedItems.Select(g => g.Element.Value).Aggregate(values.Add);
            var error = groups.UnorderedItems.Sum(g => g.Element.Error);
            var hasConverged = error <= Math.Max(options.AbsoluteTolerance, options.RelativeTolerance * values.Size(value));
            if (hasConverged || evaluations >= options.MaxEvaluations)
                return new IntegralEstimate<T>(value, error, evaluations, hasConverged);

            // Cut all pieces with an error near the largest one, so that the sum above is not computed for each of them.
            var limit = 0.25 * groups.Peek().Error;
            while (groups.Count > 0 && groups.Peek().Error >= limit && evaluations < options.MaxEvaluations)
                foreach (var (cell, v) in groups.Dequeue().Parts)
                    Cut(cell, v);
        }
    }

    /// <inheritdoc />
    public override string ToString() => $"{nameof(XGaFloat64IntegrationDomain)}({Dimension}, {Count})";
}
