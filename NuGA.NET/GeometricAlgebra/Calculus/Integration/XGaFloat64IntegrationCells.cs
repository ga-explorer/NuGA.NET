using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Calculus.Integration;

using Parametrization = Func<IReadOnlyList<Float64ScalarJet>, XGaFloat64MultivectorJet>;

/// <summary>One oriented piece of a domain of integration.</summary>
internal abstract class IntegrationCell(XGaFloat64Processor processor, int vSpaceDimensions, double sign, int dimension)
{
    public XGaFloat64Processor Processor { get; } = processor;

    public int VSpaceDimensions { get; } = vSpaceDimensions;

    /// <summary>The factor of the orientation, +1 or −1.</summary>
    public double Sign { get; } = sign;

    public int Dimension { get; } = dimension;

    public abstract IntegrationCell WithSign(double sign);

    /// <summary>The position, the oriented blade of the tangent vectors, and the weight at every node.</summary>
    public abstract IEnumerable<(XGaFloat64Vector Position, XGaFloat64KVector Blade, double Weight)> GetNodes(IReadOnlyList<int> order);

    public abstract IEnumerable<IntegrationCell> GetFaces();

    /// <summary>Smaller pieces that together are the same domain.</summary>
    public abstract IEnumerable<IntegrationCell> Split();

    /// <summary>The number of nodes for each coordinate.</summary>
    protected int[] GetCounts(IReadOnlyList<int> order)
        => order.Count == 1
            ? Enumerable.Repeat(order[0], Dimension).ToArray()
            : order.Count == Dimension
                ? order.ToArray()
                : throw new ArgumentException($"Expected one order for each of the {Dimension} coordinates.", nameof(order));

    protected static double Parity(int i) => i % 2 == 0 ? 1 : -1;

    /// <summary>The two parts of a simplex that is cut in the middle of its longest edge.</summary>
    protected static double[][][] Halves(double[][] corners)
    {
        var (longest, first, second) = (-1d, 0, 0);
        for (var i = 0; i < corners.Length; i++)
            for (var j = i + 1; j < corners.Length; j++)
            {
                var length = corners[i].Zip(corners[j], (a, b) => (a - b) * (a - b)).Sum();
                if (length > longest) (longest, first, second) = (length, i, j);
            }

        var middle = corners[first].Zip(corners[second], (a, b) => 0.5 * (a + b)).ToArray();
        var (left, right) = ((double[][])corners.Clone(), (double[][])corners.Clone());
        left[second] = middle;
        right[first] = middle;

        return [left, right];
    }
}

/// <summary>The image of a box or a simplex of parameters. The parameters are start + Σ uᵢ·edges[i].</summary>
internal sealed class MappedCell(
    XGaFloat64Processor processor, int vSpaceDimensions, Parametrization map, double[] start, double[][] edges, double sign,
    bool isSimplex, bool[] periodic)
    : IntegrationCell(processor, vSpaceDimensions, sign, edges.Length)
{
    public Parametrization Map => map;

    public double[] Start => start;

    public double[][] Edges => edges;

    public bool IsSimplex => isSimplex;

    public bool[] Periodic => periodic;

    private MappedCell With(double[] newStart, double[][] newEdges, double newSign, bool simplex, bool[] newPeriodic)
        => new(Processor, VSpaceDimensions, map, newStart, newEdges, newSign, simplex, newPeriodic);

    public override IntegrationCell WithSign(double newSign) => With(start, edges, newSign, isSimplex, periodic);

    public override IEnumerable<(XGaFloat64Vector, XGaFloat64KVector, double)> GetNodes(IReadOnlyList<int> order)
    {
        var m = Dimension;
        var truncation = JetTruncation.Directions(m);
        if (m == 0)
        {
            var point = map(start.Select(u => Float64ScalarJet.Constant(truncation, u)).ToArray()).Value;

            return [(XGaFloat64IntegrationDomain.RequireVector(point), Processor.Scalar(Sign), 1d)];
        }

        var counts = GetCounts(order);
        var rule = isSimplex
            ? QuadratureRule.Simplex(m, counts.Max())
            : QuadratureRule.Product(counts
                .Select((c, i) => periodic[i] ? QuadratureRule.Periodic(4 * c) : QuadratureRule.GaussLegendre(c)).ToArray());

        return Enumerable.Range(0, rule.Count).Select(k =>
        {
            var node = rule.Nodes[k];
            var x = map(start.Select((s, row) =>
            {
                var c = new double[m + 1];
                c[0] = s;
                for (var i = 0; i < m; i++)
                {
                    c[i + 1] = edges[i][row];
                    c[0] += node[i] * edges[i][row];
                }

                return new Float64ScalarJet(truncation, c);
            }).ToArray());
            XGaFloat64KVector blade = Processor.Scalar(Sign);
            for (var i = 1; i <= m; i++) blade = blade.Op((XGaFloat64KVector)x.Derivative(i).GetVectorPart());

            return (XGaFloat64IntegrationDomain.RequireVector(x.Value), blade, rule.Weights[k]);
        });
    }

    private double[] Move(double[] point, int edge, double factor) => point.Zip(edges[edge], (a, b) => a + factor * b).ToArray();

    public override IEnumerable<IntegrationCell> GetFaces()
    {
        var m = Dimension;
        if (isSimplex)
        {
            double[][] corners = [start, .. Enumerable.Range(0, m).Select(i => Move(start, i, 1))];

            return Enumerable.Range(0, m + 1).Select(i =>
            {
                var rest = corners.Where((_, j) => j != i).ToArray();

                return With(rest[0], rest.Skip(1).Select(c => c.Zip(rest[0], (a, b) => a - b).ToArray()).ToArray(),
                    Sign * Parity(i), m > 2, new bool[m - 1]);
            });
        }

        // The two faces of a periodic coordinate are the same and have opposite signs.
        return Enumerable.Range(0, m).Where(i => !periodic[i]).SelectMany(i =>
        {
            var restEdges = edges.Where((_, j) => j != i).ToArray();
            var restPeriodic = periodic.Where((_, j) => j != i).ToArray();

            return new IntegrationCell[]
            {
                With(Move(start, i, 1), restEdges, Sign * Parity(i), false, restPeriodic),
                With(start, restEdges, -Sign * Parity(i), false, restPeriodic)
            };
        });
    }

    public override IEnumerable<IntegrationCell> Split()
    {
        var m = Dimension;
        if (isSimplex)
        {
            double[][] corners = [start, .. Enumerable.Range(0, m).Select(i => Move(start, i, 1))];

            return Halves(corners).Select(c =>
                With(c[0], c.Skip(1).Select(v => v.Zip(c[0], (a, b) => a - b).ToArray()).ToArray(), Sign, true, periodic));
        }

        var halfEdges = edges.Select(e => e.Select(x => 0.5 * x).ToArray()).ToArray();

        return Enumerable.Range(0, 1 << m).Select(mask =>
        {
            var s = start;
            for (var i = 0; i < m; i++)
                if ((mask >> i & 1) != 0)
                    s = Move(s, i, 0.5);

            return With(s, halfEdges, Sign, false, new bool[m]);
        });
    }
}

/// <summary>A flat simplex with the given corners.</summary>
internal sealed class SimplexCell(XGaFloat64Processor processor, double[][] corners, double sign)
    : IntegrationCell(processor, corners[0].Length, sign, corners.Length - 1)
{
    private XGaFloat64KVector? _blade;

    public double[][] Corners => corners;

    /// <summary>The edges from the first corner.</summary>
    public double[][] GetEdges() => corners.Skip(1).Select(c => c.Zip(corners[0], (a, b) => a - b).ToArray()).ToArray();

    private XGaFloat64KVector Blade
        => _blade ??= GetEdges().Aggregate(
            (XGaFloat64KVector)Processor.Scalar(Sign), (b, v) => b.Op((XGaFloat64KVector)Processor.Vector(v)));

    public override IntegrationCell WithSign(double newSign) => new SimplexCell(Processor, corners, newSign);

    public override IEnumerable<(XGaFloat64Vector, XGaFloat64KVector, double)> GetNodes(IReadOnlyList<int> order)
    {
        if (Dimension == 0) return [(Processor.Vector(corners[0]), Blade, 1d)];
        var rule = QuadratureRule.Simplex(Dimension, GetCounts(order).Max());
        var edges = GetEdges();

        return Enumerable.Range(0, rule.Count).Select(k => (
            Processor.Vector(corners[0].Select((c, row) => c + edges.Select((e, i) => rule.Nodes[k][i] * e[row]).Sum()).ToArray()),
            Blade, rule.Weights[k]));
    }

    public override IEnumerable<IntegrationCell> GetFaces()
        => Enumerable.Range(0, corners.Length)
            .Select(i => new SimplexCell(Processor, corners.Where((_, j) => j != i).ToArray(), Sign * Parity(i)));

    public override IEnumerable<IntegrationCell> Split() => Halves(corners).Select(c => new SimplexCell(Processor, c, Sign));

    /// <summary>The volume of the edges in the metric. The signed volume needs as many edges as dimensions.</summary>
    public double GetSize(bool isSigned)
    {
        if (Dimension == 0) return isSigned ? Sign : 1;
        var edges = DenseMatrix.OfRowArrays(GetEdges());
        var factorial = 1d;
        for (var k = 2; k <= Dimension; k++) factorial *= k;
        if (isSigned) return Sign * edges.Determinant() / factorial;
        var metric = DenseMatrix.CreateDiagonal(
            VSpaceDimensions, VSpaceDimensions, i => Processor.VectorTerm(i).Sp(Processor.VectorTerm(i)));

        return Math.Sqrt(Math.Abs((edges * metric * edges.Transpose()).Determinant())) / factorial;
    }
}
