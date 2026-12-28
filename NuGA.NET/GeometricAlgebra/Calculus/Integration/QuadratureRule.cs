using System.Collections.Concurrent;

namespace NuGA.NET.GeometricAlgebra.Calculus.Integration;

/// <summary>
/// Points and weights of an integral over a box [0, 1]^m or over the simplex uᵢ ≥ 0, Σ uᵢ ≤ 1. All weights are positive.
/// </summary>
public sealed class QuadratureRule
{
    private static readonly ConcurrentDictionary<int, QuadratureRule> GaussRules = new();

    private QuadratureRule(double[][] nodes, double[] weights, int dimension)
    {
        Nodes = nodes;
        Weights = weights;
        Dimension = dimension;
    }

    /// <summary>The coordinates of the nodes.</summary>
    public IReadOnlyList<IReadOnlyList<double>> Nodes { get; }

    /// <summary>One weight for each node.</summary>
    public IReadOnlyList<double> Weights { get; }

    /// <summary>The number of coordinates.</summary>
    public int Dimension { get; }

    /// <summary>The number of nodes.</summary>
    public int Count => Weights.Count;

    /// <summary>The rule of Gauss and Legendre on [0, 1]. It is exact for polynomials up to the degree 2·count − 1.</summary>
    public static QuadratureRule GaussLegendre(int count)
    {
        if (count is < 1 or > 1000)
            throw new ArgumentOutOfRangeException(nameof(count), "The number of nodes must be between 1 and 1000.");

        return GaussRules.GetOrAdd(count, static n =>
        {
            var nodes = new double[n][];
            var weights = new double[n];
            for (var i = 0; i < (n + 1) / 2; i++)
            {
                var x = Math.Cos(Math.PI * (i + 0.75) / (n + 0.5));
                for (var k = 0; k < 100; k++)
                {
                    var (p, d) = Legendre(n, x);
                    var step = p / d;
                    x -= step;
                    if (Math.Abs(step) <= 1e-15) break;
                }

                if (2 * i + 1 == n) x = 0;
                var derivative = Legendre(n, x).Derivative;
                nodes[i] = [0.5 * (1 - x)];
                nodes[n - 1 - i] = [0.5 * (1 + x)];
                weights[i] = weights[n - 1 - i] = 1 / ((1 - x * x) * derivative * derivative);
            }

            return new QuadratureRule(nodes, weights, 1);
        });
    }

    /// <summary>
    /// Equal weights at equal distances, for a function whose period is the interval. It is exact for trigonometric polynomials up to
    /// the degree count − 1, and it converges faster than any power for a smooth function.
    /// </summary>
    public static QuadratureRule Periodic(int count)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(count);

        return new QuadratureRule(
            Enumerable.Range(0, count).Select(i => new[] { (i + 0.5) / count }).ToArray(), Enumerable.Repeat(1d / count, count).ToArray(), 1);
    }

    /// <summary>
    /// A rule on the simplex with count^dimension nodes, exact for polynomials up to the total degree 2·count − dimension. It is the
    /// Gauss rule of a box that is mapped to the simplex, so the nodes are not symmetric in the corners.
    /// </summary>
    public static QuadratureRule Simplex(int dimension, int count)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(dimension);
        var box = Product(Enumerable.Repeat(GaussLegendre(count), dimension).ToArray());
        var nodes = new double[box.Count][];
        var weights = box.Weights.ToArray();
        for (var k = 0; k < nodes.Length; k++)
        {
            nodes[k] = new double[dimension];
            var rest = 1d;
            for (var i = 0; i < dimension; i++)
            {
                nodes[k][i] = rest * box.Nodes[k][i];
                weights[k] *= rest;
                rest *= 1 - box.Nodes[k][i];
            }
        }

        return new QuadratureRule(nodes, weights, dimension);
    }

    /// <summary>The rule on the product of the domains. The first coordinate changes slowest.</summary>
    public static QuadratureRule Product(params QuadratureRule[] rules)
    {
        double[][] nodes = [[]];
        double[] weights = [1];
        foreach (var r in rules)
        {
            nodes = nodes.SelectMany(a => r.Nodes.Select(b => (double[])[.. a, .. b])).ToArray();
            weights = weights.SelectMany(a => r.Weights.Select(b => a * b)).ToArray();
        }

        return new QuadratureRule(nodes, weights, rules.Sum(r => r.Dimension));
    }

    /// <summary>The Legendre polynomial of degree n and its derivative.</summary>
    private static (double Value, double Derivative) Legendre(int n, double x)
    {
        var (a, b) = (1d, x);
        for (var k = 2; k <= n; k++) (a, b) = (b, ((2 * k - 1) * x * b - (k - 1) * a) / k);

        return (b, n * (x * b - a) / (x * x - 1));
    }
}
