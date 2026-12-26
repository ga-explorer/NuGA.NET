using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;

namespace NuGA.NET.QuadraticSpaces.Estimation;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>Pairs of measured objects. Each object has a point, and it can have a radius or a direction as well.</summary>
internal abstract class FitResiduals
{
    protected FitResiduals(RealVector[] x, RealVector[] y, double[] weights)
    {
        (X, Y, Weights) = (x, y, weights);
        Size = Math.Sqrt(Enumerable.Range(0, x.Length).Sum(i => weights[i] * (x[i].DotProduct(x[i]) + y[i].DotProduct(y[i]))));
    }

    protected RealVector[] X { get; private set; }

    protected RealVector[] Y { get; private set; }

    public double[] Weights { get; }

    /// <summary>The size of the numbers whose differences are the residuals.</summary>
    public double Size { get; protected set; }

    protected int N => X[0].Count;

    /// <summary>The centres of the objects and the root of the mean square distance of the targets from their centre.</summary>
    public (RealVector Source, RealVector Target, double Spread) GetCenters()
    {
        var total = Weights.Sum();
        var (a, b) = (Mean(X), Mean(Y));

        return (a, b, Math.Sqrt(Enumerable.Range(0, Y.Length).Sum(i => Weights[i] / total * (Y[i] - b).DotProduct(Y[i] - b))));
    }

    private RealVector Mean(RealVector[] x)
    {
        var total = Weights.Sum();

        return x.Select((v, i) => v * (Weights[i] / total)).Aggregate((v, w) => v + w);
    }

    /// <summary>Changes to coordinates with other origins and another unit of length.</summary>
    public virtual void Localize(RealVector sourceOrigin, RealVector targetOrigin, double unit)
    {
        X = X.Select(v => (v - sourceOrigin) / unit).ToArray();
        Y = Y.Select(v => (v - targetOrigin) / unit).ToArray();
        Size /= unit;
    }

    /// <summary>The residuals of a map and, if there are fields, their Jacobian matrix for the generators.</summary>
    public (RealVector, RealMatrix?) Evaluate(RealMatrix map, VelocityField[]? fields)
    {
        var rows = new List<(double Value, double[]? Rates)>();
        for (var i = 0; i < X.Length; i++)
        {
            var root = Math.Sqrt(Weights[i]);
            void Add(double value, Func<VelocityField, double> rate)
                => rows.Add((root * value, fields is null ? null : Array.ConvertAll(fields, f => root * rate(f))));
            void AddVector(RealVector value, Func<VelocityField, RealVector> rate)
            {
                var rates = fields is null ? null : Array.ConvertAll(fields, f => rate(f));
                for (var j = 0; j < value.Count; j++)
                {
                    var k = j;
                    rows.Add((root * value[k], rates is null ? null : Array.ConvertAll(rates, v => root * v[k])));
                }
            }

            AddResiduals(i, map, Add, AddVector);
        }

        return (DenseVector.Create(rows.Count, i => rows[i].Value),
            fields is null ? null : DenseMatrix.Create(rows.Count, fields.Length, (i, j) => rows[i].Rates![j]));
    }

    protected delegate void AddNumber(double value, Func<VelocityField, double> rate);

    protected delegate void AddVector(RealVector value, Func<VelocityField, RealVector> rate);

    protected abstract void AddResiduals(int i, RealMatrix map, AddNumber addNumber, AddVector addVector);

    /// <summary>The image of a point or of the centre of a sphere, and the weight of the image.</summary>
    protected (RealVector Image, double Weight) Map(RealMatrix map, int i, double radius = 0)
    {
        var (n, x) = (N, X[i]);
        var s = 0.5 * (x.DotProduct(x) - radius * radius);
        var z = map * DenseVector.Create(n + 2, j => j < n ? x[j] : j == n ? 1 : s);

        return (z.SubVector(0, n) / z[n], z[n]);
    }

    /// <summary>Good starts of the iteration.</summary>
    public abstract List<RealMatrix> GetStarts(TransformationGroup group);

    /// <summary>The optimal translation, rotation, rigid motion or similarity between the points.</summary>
    /// <param name="group">The group.</param>
    /// <param name="radii">The numerator and the denominator that the radii add to the scaling factor.</param>
    protected RealMatrix GetBestSimilarity(TransformationGroup group, (double Top, double Bottom) radii = default)
    {
        var zero = new DenseVector(N);
        var (a, b) = group == TransformationGroup.Rotation ? (zero, zero) : (Mean(X), Mean(Y));
        if (group == TransformationGroup.Translation)
            return TransformationMap.OfMotion(new EuclideanMotion(DenseMatrix.CreateIdentity(N), b - a));

        var m = (RealMatrix)new DenseMatrix(N, N);
        for (var i = 0; i < X.Length; i++) m += (Y[i] - b).OuterProduct(Weights[i] * (X[i] - a));
        var r = TransformationMap.NearestRotation(m);
        var s = 1d;
        if (group is TransformationGroup.Similarity or TransformationGroup.Conformal)
        {
            var top = r.PointwiseMultiply(m).RowSums().Sum() + radii.Top;
            var bottom = Enumerable.Range(0, X.Length).Sum(i => Weights[i] * (X[i] - a).DotProduct(X[i] - a)) + radii.Bottom;
            if (top > 0 && bottom > 0) s = top / bottom;
        }

        return TransformationMap.OfMotion(new EuclideanMotion(r, b - s * (r * a), s));
    }
}

/// <summary>Points and their targets. The residuals are the coordinates of the differences.</summary>
internal sealed class PointResiduals(RealVector[] x, RealVector[] y, double[] weights) : FitResiduals(x, y, weights)
{
    protected override void AddResiduals(int i, RealMatrix map, AddNumber addNumber, AddVector addVector)
    {
        var image = Map(map, i).Image;
        addVector(image - Y[i], f => f.At(image));
    }

    public override List<RealMatrix> GetStarts(TransformationGroup group)
    {
        var starts = new List<RealMatrix> { GetBestSimilarity(group) };
        if (group == TransformationGroup.Conformal && GetProjectiveStart() is { } start) starts.Add(start);

        return starts;
    }

    /// <summary>A conformal map from the linear conditions Y ∼ M·X on the null coordinates.</summary>
    private RealMatrix? GetProjectiveStart()
    {
        var (k, size) = (X.Length, N + 2);
        if (k * (N + 1) < size * size - 1) return null;

        RealVector Lift(RealVector x) => DenseVector.Create(size, j => j < N ? x[j] : j == N ? 1 : 0.5 * x.DotProduct(x));
        var rows = new DenseMatrix(k * size, size * size);
        for (var i = 0; i < k; i++)
        {
            // The rows of the projector out of Y must vanish on M·X.
            var (x, y) = (Lift(X[i]), Lift(Y[i]));
            var projector = DenseMatrix.CreateIdentity(size) - y.OuterProduct(y) / y.DotProduct(y);
            x *= Math.Sqrt(Weights[i]) / x.L2Norm();
            for (var a = 0; a < size; a++)
                for (var b = 0; b < size; b++)
                    for (var c = 0; c < size; c++)
                        rows[i * size + a, b * size + c] = projector[a, b] * x[c];
        }

        // The matrix is the right singular vector of the smallest singular value.
        var triangle = rows.QR(MathNet.Numerics.LinearAlgebra.Factorization.QRMethod.Thin).R;
        var last = triangle.SafeSvd().VT.Row(size * size - 1);
        var m = (RealMatrix)DenseMatrix.Create(size, size, (a, b) => last[a * size + b]);
        var scale = (TransformationMap.Adjoint(m) * m).Trace() / size;
        if (!(scale > 0)) return null;

        m /= Math.Sqrt(scale);
        if (X.Sum(x => (m * Lift(x))[N]) < 0) m = -m;

        // Newton steps to the nearest matrix that keeps the metric.
        for (var i = 0; i < 30; i++)
        {
            if (!m.Enumerate().All(double.IsFinite) || !(m.ConditionNumber() < 1e8)) return null;

            var step = 0.5 * (TransformationMap.Adjoint(m.Inverse()) - m);
            m += step;
            if (step.FrobeniusNorm() <= 1e-14 * m.FrobeniusNorm()) return m;
        }

        return null;
    }
}

/// <summary>Spheres and their targets. The residuals are the differences of the centres and of the radii.</summary>
internal sealed class SphereResiduals : FitResiduals
{
    private double[] _r, _s;

    public SphereResiduals(RealVector[] x, double[] r, RealVector[] y, double[] s, double[] weights) : base(x, y, weights)
    {
        (_r, _s) = (r, s);
        Size = double.Hypot(Size, Math.Sqrt(s.Select((v, i) => weights[i] * v * v).Sum()));
    }

    public override void Localize(RealVector sourceOrigin, RealVector targetOrigin, double unit)
    {
        base.Localize(sourceOrigin, targetOrigin, unit);
        (_r, _s) = (_r.Select(v => v / unit).ToArray(), _s.Select(v => v / unit).ToArray());
    }

    protected override void AddResiduals(int i, RealMatrix map, AddNumber addNumber, AddVector addVector)
    {
        var (c, w) = Map(map, i, _r[i]);
        var r = _r[i] / Math.Abs(w);
        // The image sphere of a conformal map has the centre velocity v(c) − ½r²b and the radius rate (λ − b·c)·r.
        addVector(c - Y[i], f => f.At(c) - 0.5 * r * r * f.Special);
        addNumber(r - _s[i], f => (f.Scale - f.Special.DotProduct(c)) * r);
    }

    public override List<RealMatrix> GetStarts(TransformationGroup group) =>
        [GetBestSimilarity(group, (_r.Select((r, i) => Weights[i] * r * _s[i]).Sum(), _r.Select((r, i) => Weights[i] * r * r).Sum()))];
}

/// <summary>Lines or planes: points with unit directions d and targets with unit directions e.</summary>
internal sealed class DirectedResiduals : FitResiduals
{
    private readonly RealVector[]? _d;
    private readonly RealVector[] _e;
    private readonly bool _isLine;
    private double _factor;

    /// <summary>Creates the residuals. Without directions d the source objects are points.</summary>
    public DirectedResiduals(RealVector[] x, RealVector[]? d, RealVector[] y, RealVector[] e, double[] weights, double directionWeight, bool isLine)
        : base(x, y, weights)
    {
        (_d, _e, _isLine, _factor) = (d, e, isLine, Math.Sqrt(directionWeight));
        Size = double.Hypot(Size, Math.Sqrt(weights.Sum()));
    }

    public override void Localize(RealVector sourceOrigin, RealVector targetOrigin, double unit)
    {
        base.Localize(sourceOrigin, targetOrigin, unit);
        // The weight of the directions belongs to the original unit of length.
        _factor /= unit;
    }

    private RealVector Across(int i, RealVector z) => z - _e[i].DotProduct(z) * _e[i];

    protected override void AddResiduals(int i, RealMatrix map, AddNumber addNumber, AddVector addVector)
    {
        var image = Map(map, i).Image;
        if (_isLine) addVector(Across(i, image - Y[i]), f => Across(i, f.At(image)));
        else addNumber(_e[i].DotProduct(image - Y[i]), f => _e[i].DotProduct(f.At(image)));

        if (_d is null) return;

        var d = map.SubMatrix(0, N, 0, N) * _d[i];
        addVector(_factor * (d - _e[i]), f => _factor * (f.Angular * d));
    }

    public override List<RealMatrix> GetStarts(TransformationGroup group)
    {
        List<RealMatrix> rotations;
        if (group == TransformationGroup.Translation) rotations = [DenseMatrix.CreateIdentity(N)];
        else if (_d is null) rotations = TransformationMap.GetRotations(N);
        else
        {
            var m = (RealMatrix)new DenseMatrix(N, N);
            for (var i = 0; i < _d.Length; i++) m += _e[i].OuterProduct(Weights[i] * _d[i]);
            rotations = [TransformationMap.NearestRotation(m)];
        }

        return rotations.Select(r => TransformationMap.OfMotion(WithRotation(r, group))).ToList();
    }

    /// <summary>The best translation and scaling factor for a rotation. The residuals are linear in both.</summary>
    private EuclideanMotion WithRotation(RealMatrix r, TransformationGroup group)
    {
        if (group == TransformationGroup.Rotation) return new EuclideanMotion(r, new DenseVector(N));

        var hasScale = group == TransformationGroup.Similarity;
        var (rows, right) = (new List<RealVector>(), new List<double>());
        for (var i = 0; i < X.Length; i++)
        {
            var root = Math.Sqrt(Weights[i]);
            var z = r * X[i];
            var b = hasScale ? Y[i] : Y[i] - z;
            for (var j = 0; j < (_isLine ? N : 1); j++)
            {
                var row = _isLine ? Across(i, DenseVector.Create(N, k => k == j ? 1 : 0)) : _e[i];
                rows.Add(root * (hasScale ? DenseVector.OfEnumerable(row.Append(row.DotProduct(z))) : row));
                right.Add(root * row.DotProduct(b));
            }
        }

        var u = LeastSquares.Solve(DenseMatrix.OfRowVectors(rows), DenseVector.OfEnumerable(right), 1e-10);

        return new EuclideanMotion(r, u.SubVector(0, N), hasScale && u[N] > 1e-3 ? u[N] : 1);
    }
}
