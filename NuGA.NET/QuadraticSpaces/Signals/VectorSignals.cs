namespace NuGA.NET.QuadraticSpaces.Signals;

/// <summary>Status of one sample of a <see cref="PolarDecomposition"/>.</summary>
public enum PolarStatus : sbyte
{
    /// <summary>0 &lt; θ &lt; π: a unique rotation plane.</summary>
    Regular = 0,
    /// <summary>|x| ≤ zero tolerance: no direction; the similitude is the zero map.</summary>
    Zero = 1,
    /// <summary>x̂ = e: the rotation is the identity.</summary>
    Aligned = 2,
    /// <summary>x̂ = −e: no unique rotation plane.</summary>
    Antipodal = 3,
}

/// <summary>How the convolutions are evaluated.</summary>
public enum ConvolutionMethod
{
    /// <summary>FFT when min(T, L) &gt; 32 and T·L &gt; <see cref="VectorSignals.FftCrossover"/>, else direct sums.</summary>
    Auto,
    /// <summary>Direct sums.</summary>
    Direct,
    /// <summary>FFTs of length ≥ T + L − 1.</summary>
    Fft,
}

/// <summary>
/// What to do with a sample along −e, where the polar rotation has no unique plane: skip it (it contributes nothing
/// and is counted), throw, or rotate by π in the plane e ∧ p of a fallback vector p.
/// </summary>
public sealed class AntipodalPolicy
{
    private AntipodalPolicy(int kind, double[]? fallback)
    {
        Kind = kind;
        FallbackVector = fallback;
    }

    internal int Kind { get; }

    /// <summary>The fallback vector p, or null for <see cref="Skip"/> and <see cref="Raise"/>.</summary>
    public double[]? FallbackVector { get; }

    /// <summary>The sample contributes nothing (the default).</summary>
    public static AntipodalPolicy Skip { get; } = new(0, null);

    /// <summary>An <see cref="ArgumentException"/> is thrown.</summary>
    public static AntipodalPolicy Raise { get; } = new(1, null);

    /// <summary>Rotate by π in the plane e ∧ p; p must not be parallel to e.</summary>
    public static AntipodalPolicy Fallback(double[] p)
    {
        ArgumentNullException.ThrowIfNull(p);
        return new AntipodalPolicy(2, (double[])p.Clone());
    }
}

/// <summary>Polar data of a batch of vectors, one entry per sample (arrays are row-major).</summary>
public sealed class PolarDecomposition
{
    internal PolarDecomposition(int reference, int dimensions, int count)
    {
        Reference = reference;
        Dimensions = dimensions;
        Magnitudes = new double[count];
        Cosines = Enumerable.Repeat(1.0, count).ToArray();
        Sines = new double[count];
        Angles = new double[count];
        PlaneVectors = new double[count * dimensions];
        Status = new PolarStatus[count];
    }

    /// <summary>The index r of the reference axis e = e_r.</summary>
    public int Reference { get; }

    /// <summary>The dimension n of the vectors.</summary>
    public int Dimensions { get; }

    /// <summary>The number of samples T.</summary>
    public int Count => Magnitudes.Length;

    /// <summary>|x|.</summary>
    public double[] Magnitudes { get; }

    /// <summary>c = cos θ.</summary>
    public double[] Cosines { get; }

    /// <summary>s = sin θ ≥ 0.</summary>
    public double[] Sines { get; }

    /// <summary>θ ∈ [0, π].</summary>
    public double[] Angles { get; }

    /// <summary>The plane vectors b (unit, orthogonal to e), T·n values; zero rows where undefined.</summary>
    public double[] PlaneVectors { get; }

    /// <summary>The status of each sample.</summary>
    public PolarStatus[] Status { get; }
}

/// <summary>Output of <see cref="VectorSignals.VVConvolve"/>.</summary>
/// <param name="Y">The output, T·n values on the grid of x.</param>
/// <param name="ZeroCount">Samples of x with |x| ≤ the zero tolerance.</param>
/// <param name="AntipodalCount">Samples of x along −e.</param>
/// <param name="Method">The method used, Direct or Fft.</param>
public sealed record VVConvolutionResult(double[] Y, int ZeroCount, int AntipodalCount, ConvolutionMethod Method);

/// <summary>A complex array of Rows×Cols values (plane-major), with the frequencies of a spectrum when it is one.</summary>
public sealed record PlanarArray(double[] Re, double[] Im, int Rows, int Cols, double[] Omegas);

/// <summary>
/// Batched polar scale-rotations, the vector-valued (VV) convolution of Dalal and Sandoval, and planar Fourier
/// transforms over a Euclidean space. This is a port of NuGApy's <c>nuga.signals.vector_signals</c> (the
/// reference implementation); NuGA-Rust's <c>nuga::signals</c> carries the same algorithms.
/// <para>
/// Arrays are flat row-major doubles with explicit sizes. A signal of T vectors of Rⁿ is T·n values. A sequence
/// of n×n matrices is T·n·n values. A set of planes (u, w) is P·2·n values, where a zero w marks a line.
/// </para>
/// <para>
/// Polar rotation of x ≠ 0: c = x̂·e, s = |x̂ − c e|, b = (x̂ − c e)/s. M = I + (c−1)(eeᵀ + bbᵀ) + s(beᵀ − ebᵀ)
/// is the smallest rotation taking e to x̂. The polar similitude v ↦ |x| M v is Dalal's |x| X^{−1/2} v X^{1/2},
/// with X = e x̂. As a NuGA object it is <c>space.Similitude([m, e], |x|)</c> with m = cos(θ/2) e + sin(θ/2) b;
/// the last normal is applied first.
/// </para>
/// <para>
/// Transforms: X(ω) = Σ_k z(t_k) e^{−iω t_k} Δt, with t_k = t0 + kΔt and z = x·u + i x·w.
/// </para>
/// </summary>
public static class VectorSignals
{
    /// <summary>The default threshold on s = sin θ below which a sample counts as aligned or antipodal.</summary>
    public const double DefaultAntipodalTolerance = 1e-12;

    /// <summary>Above T·L (with min(T, L) &gt; 32), <see cref="ConvolutionMethod.Auto"/> switches to FFTs.</summary>
    public const int FftCrossover = 4096;

    // ---------------------------------------------------------------------------------------- validation
    private static int CheckSignal(double[] x, int n, string name)
    {
        ArgumentNullException.ThrowIfNull(x, name);
        if (n < 1) throw new ArgumentException($"{name} must have at least one coordinate.");
        if (x.Length % n != 0)
            throw new ArgumentException($"{name} must be a (T, n) array of vectors; got {x.Length} values for n = {n}.");
        foreach (var v in x)
            if (!double.IsFinite(v)) throw new ArgumentException($"{name} contains NaN or infinity.");
        return x.Length / n;
    }

    private static void CheckReference(int reference, int n)
    {
        if (reference < 0 || reference >= n)
            throw new ArgumentException($"reference index {reference} is out of range for dimension {n}.");
    }

    private static double CheckStep(double dt)
    {
        if (!(double.IsFinite(dt) && dt > 0.0)) throw new ArgumentException("dt must be a positive finite number.");
        return dt;
    }

    private static ConvolutionMethod Resolve(ConvolutionMethod method, int t, int l)
    {
        if (method != ConvolutionMethod.Auto) return method;
        return Math.Min(t, l) > 32 && (long)t * l > FftCrossover ? ConvolutionMethod.Fft : ConvolutionMethod.Direct;
    }

    private static double Dot(ReadOnlySpan<double> a, ReadOnlySpan<double> b)
    {
        var s = 0.0;
        for (var i = 0; i < a.Length; i++) s += a[i] * b[i];
        return s;
    }

    // ---------------------------------------------------------------------------------------- polar data
    /// <summary>
    /// Returns the magnitude, the angle from e_reference and the rotation-plane vector of each row of x (T·n values).
    /// s is computed from the off-reference coordinates as |x_⊥| / |x|, so there is no cancellation of 1 + c. Each
    /// row is scaled by its largest coordinate first, so tiny and huge vectors neither underflow nor overflow.
    /// </summary>
    public static PolarDecomposition Decompose(double[] x, int n, int reference = 0,
        double antipodalTolerance = DefaultAntipodalTolerance, double zeroTolerance = 0.0)
    {
        var t = CheckSignal(x, n, "x");
        CheckReference(reference, n);
        if (!(antipodalTolerance >= 0.0 && zeroTolerance >= 0.0)) throw new ArgumentException("Tolerances must be non-negative.");
        var pd = new PolarDecomposition(reference, n, t);
        for (var k = 0; k < t; k++)
        {
            var row = x.AsSpan(k * n, n);
            var scale = 0.0;
            foreach (var v in row) scale = Math.Max(scale, Math.Abs(v));
            var safe = scale > 0.0 ? scale : 1.0;
            double mag2 = 0.0, perp2 = 0.0;
            for (var i = 0; i < n; i++)
            {
                var u = row[i] / safe;
                mag2 += u * u;
                if (i != reference) perp2 += u * u;
            }
            var magU = Math.Sqrt(mag2);
            var perpU = Math.Sqrt(perp2);
            var mag = magU * scale;
            if (!(mag > zeroTolerance))
            {
                pd.Status[k] = PolarStatus.Zero;
                pd.Magnitudes[k] = 0.0;
                continue;
            }
            var c = Math.Clamp(row[reference] / safe / magU, -1.0, 1.0);
            var s = Math.Clamp(perpU / magU, 0.0, 1.0);
            pd.Magnitudes[k] = mag;
            if (s <= antipodalTolerance)
            {
                if (c > 0.0)
                {
                    pd.Status[k] = PolarStatus.Aligned;
                    pd.Cosines[k] = 1.0;
                    pd.Angles[k] = 0.0;
                }
                else
                {
                    pd.Status[k] = PolarStatus.Antipodal;
                    pd.Cosines[k] = -1.0;
                    pd.Angles[k] = Math.PI;
                }
                pd.Sines[k] = 0.0;
                continue;
            }
            pd.Cosines[k] = c;
            pd.Sines[k] = s;
            pd.Angles[k] = Math.Atan2(s, c);
            for (var i = 0; i < n; i++)
                pd.PlaneVectors[k * n + i] = i == reference ? 0.0 : row[i] / safe / perpU;
        }
        return pd;
    }

    private sealed record Resolved(double[] C, double[] S, double[] B, bool[] Active);

    private static Resolved ResolvePolicy(PolarDecomposition pd, AntipodalPolicy? antipodal)
    {
        antipodal ??= AntipodalPolicy.Skip;
        var n = pd.Dimensions;
        var res = new Resolved((double[])pd.Cosines.Clone(), (double[])pd.Sines.Clone(), (double[])pd.PlaneVectors.Clone(),
            pd.Status.Select(s => s != PolarStatus.Zero).ToArray());
        double[]? fallback = null;
        if (antipodal.Kind == 2)
        {
            var p = antipodal.FallbackVector!;
            if (p.Length != n || p.Any(v => !double.IsFinite(v)))
                throw new ArgumentException("The antipodal fallback vector must be a finite vector of the space.");
            var q = (double[])p.Clone();
            q[pd.Reference] = 0.0;
            var nq = Math.Sqrt(Dot(q, q));
            if (!(nq > 0.0)) throw new ArgumentException("The antipodal fallback vector must not be parallel to the reference axis.");
            fallback = q.Select(v => v / nq).ToArray();
        }
        for (var k = 0; k < pd.Count; k++)
        {
            if (pd.Status[k] != PolarStatus.Antipodal) continue;
            switch (antipodal.Kind)
            {
                case 1:
                    throw new ArgumentException($"Sample {k} points along -e_{pd.Reference}: the polar rotation has no unique plane.");
                case 0:
                    res.Active[k] = false;
                    break;
                default:
                    Array.Copy(fallback!, 0, res.B, k * n, n);
                    res.C[k] = -1.0;
                    res.S[k] = 0.0;
                    break;
            }
        }
        return res;
    }

    /// <summary>Returns the T·n·n row-major matrices M_k of the polar rotations (zero for samples that do not contribute).</summary>
    public static double[] RotationMatrices(PolarDecomposition pd, AntipodalPolicy? antipodal = null)
    {
        ArgumentNullException.ThrowIfNull(pd);
        var rs = ResolvePolicy(pd, antipodal);
        int n = pd.Dimensions, r = pd.Reference;
        var m = new double[pd.Count * n * n];
        for (var k = 0; k < pd.Count; k++)
        {
            if (!rs.Active[k]) continue;
            double c = rs.C[k], s = rs.S[k];
            var b = rs.B.AsSpan(k * n, n);
            var o = k * n * n;
            for (var i = 0; i < n; i++)
            {
                var ei = i == r ? 1.0 : 0.0;
                for (var j = 0; j < n; j++)
                {
                    var ej = j == r ? 1.0 : 0.0;
                    var id = i == j ? 1.0 : 0.0;
                    m[o + i * n + j] = id + (c - 1.0) * (ei * ej + b[i] * b[j]) + s * (b[i] * ej - ei * b[j]);
                }
            }
        }
        return m;
    }

    /// <summary>Returns the T·n·n similarity matrices |x_k| M_k (Dalal's scale-rotation).</summary>
    public static double[] SimilarityMatrices(PolarDecomposition pd, AntipodalPolicy? antipodal = null)
    {
        var m = RotationMatrices(pd, antipodal);
        var nn = pd.Dimensions * pd.Dimensions;
        for (var k = 0; k < pd.Count; k++)
        for (var q = 0; q < nn; q++)
            m[k * nn + q] *= pd.Magnitudes[k];
        return m;
    }

    /// <summary>
    /// Returns the reflection normals [m_k, e] in NuGA column order (T·2·n values; e is applied first), the scaling
    /// factors |x_k|, and the samples that contribute. m = cos(θ/2) e + sin(θ/2) b is accurate for every θ.
    /// </summary>
    public static (double[] Normals, double[] Scaling, bool[] Active) ReflectionNormals(PolarDecomposition pd, AntipodalPolicy? antipodal = null)
    {
        ArgumentNullException.ThrowIfNull(pd);
        var rs = ResolvePolicy(pd, antipodal);
        int n = pd.Dimensions, r = pd.Reference;
        var normals = new double[pd.Count * 2 * n];
        for (var k = 0; k < pd.Count; k++)
        {
            var theta = Math.Atan2(rs.S[k], rs.C[k]);
            if (pd.Status[k] == PolarStatus.Antipodal && rs.Active[k]) theta = Math.PI;
            double ch = Math.Cos(theta / 2.0), sh = Math.Sin(theta / 2.0);
            for (var i = 0; i < n; i++)
            {
                var ei = i == r ? 1.0 : 0.0;
                normals[k * 2 * n + i] = ch * ei + sh * rs.B[k * n + i];
                normals[k * 2 * n + n + i] = ei;
            }
        }
        return (normals, (double[])pd.Magnitudes.Clone(), rs.Active);
    }

    // ---------------------------------------------------------------------------------------- batched maps
    /// <summary>
    /// Returns the pairwise scale-rotations |x_k| R_{x_k}(v_k). v holds T·n values, or n values used for every sample.
    /// Samples that do not contribute give zero rows. The cost is O(T n).
    /// </summary>
    public static double[] ScaleRotateBatch(PolarDecomposition pd, double[] v, AntipodalPolicy? antipodal = null)
    {
        ArgumentNullException.ThrowIfNull(pd);
        ArgumentNullException.ThrowIfNull(v);
        int n = pd.Dimensions, r = pd.Reference, t = pd.Count;
        var broadcast = v.Length == n && t != 1;
        if (!broadcast)
        {
            if (CheckSignal(v, n, "v") != t) throw new ArgumentException("x and v must have the same number of samples.");
        }
        else if (v.Any(q => !double.IsFinite(q))) throw new ArgumentException("v contains NaN or infinity.");
        var rs = ResolvePolicy(pd, antipodal);
        var outv = new double[t * n];
        for (var k = 0; k < t; k++)
        {
            if (!rs.Active[k]) continue;
            var vk = broadcast ? v.AsSpan() : v.AsSpan(k * n, n);
            var b = rs.B.AsSpan(k * n, n);
            double c = rs.C[k], s = rs.S[k];
            var va = vk[r];
            var vb = Dot(vk, b);
            var k1 = va * (c - 1.0) - vb * s;
            var k2 = va * s + vb * (c - 1.0);
            for (var i = 0; i < n; i++) outv[k * n + i] = vk[i] + k2 * b[i];
            outv[k * n + r] += k1;
            for (var i = 0; i < n; i++) outv[k * n + i] *= pd.Magnitudes[k];
        }
        return outv;
    }

    /// <summary>
    /// Applies one similitude per sample, given by reflection normals (T·K·n values). As in
    /// <c>space.Similitude(columns)</c>, the last normal of each row is applied first. scaling has T values or one.
    /// The normals need not be unit vectors.
    /// </summary>
    public static double[] MapVectorsByReflectionsBatch(double[] normals, int k, double[] scaling, double[] v, int n)
    {
        ArgumentNullException.ThrowIfNull(normals);
        ArgumentNullException.ThrowIfNull(scaling);
        var t = CheckSignal(v, n, "v");
        if (normals.Length != t * k * n) throw new ArgumentException("normals must be a (T, K, n) array.");
        if (!(scaling.Length == t || scaling.Length == 1)) throw new ArgumentException("scaling must have one value or one per sample.");
        if (normals.Any(q => !double.IsFinite(q)) || scaling.Any(q => !double.IsFinite(q)))
            throw new ArgumentException("normals and scaling must be finite.");
        var outv = (double[])v.Clone();
        for (var s = 0; s < t; s++)
        {
            var o = outv.AsSpan(s * n, n);
            for (var j = k - 1; j >= 0; j--)
            {
                var m = normals.AsSpan((s * k + j) * n, n);
                var mm = Dot(m, m);
                if (!(mm > 0.0)) throw new ArgumentException("A reflection normal is zero.");
                var d = Dot(o, m) / mm;
                for (var i = 0; i < n; i++) o[i] -= 2.0 * d * m[i];
            }
            var sc = scaling.Length == 1 ? scaling[0] : scaling[s];
            for (var i = 0; i < n; i++) o[i] *= sc;
        }
        return outv;
    }

    // ---------------------------------------------------------------------------------------- convolution
    /// <summary>
    /// Returns the causal convolution y_k = Δt Σ_j S_j h_{k−j} of T matrices S (T·n·n values) with L vectors h (L·n
    /// values, sampled from t = 0), and the method used. The FFT path computes the n² scalar convolutions with
    /// transforms of length ≥ T + L − 1, packing two real sequences into each complex transform.
    /// </summary>
    public static (double[] Y, ConvolutionMethod Method) MatrixSequenceConvolve(double[] s, double[] h, int n, double dt = 1.0,
        ConvolutionMethod method = ConvolutionMethod.Auto)
    {
        ArgumentNullException.ThrowIfNull(s);
        if (n < 1 || s.Length % (n * n) != 0) throw new ArgumentException("s must be a (T, n, n) array.");
        if (s.Any(v => !double.IsFinite(v))) throw new ArgumentException("s contains NaN or infinity.");
        var t = s.Length / (n * n);
        var l = CheckSignal(h, n, "h");
        var d = CheckStep(dt);
        if (t == 0) return (Array.Empty<double>(), ConvolutionMethod.Direct);
        var used = Resolve(method, t, l);
        var y = new double[t * n];
        if (used == ConvolutionMethod.Direct)
        {
            for (var j = 0; j < Math.Min(l, t); j++)
            for (var k = j; k < t; k++)
            {
                var o = (k - j) * n * n;
                for (var a = 0; a < n; a++)
                {
                    var acc = 0.0;
                    for (var b = 0; b < n; b++) acc += s[o + a * n + b] * h[j * n + b];
                    y[k * n + a] += acc;
                }
            }
        }
        else
        {
            var p = SignalFft.NextPowerOfTwo(t + l - 1);
            var hr = new double[n][];
            var hi = new double[n][];
            for (var b = 0; b < n; b++)
            {
                hr[b] = new double[p];
                hi[b] = new double[p];
                for (var j = 0; j < l; j++) hr[b][j] = h[j * n + b];
                SignalFft.Transform(hr[b], hi[b], false);
            }
            for (var a = 0; a < n; a++)
            {
                var accr = new double[p];
                var acci = new double[p];
                for (var b = 0; b < n; b += 2)
                {
                    var hasB2 = b + 1 < n;
                    var re = new double[p];
                    var im = new double[p];
                    for (var k = 0; k < t; k++)
                    {
                        re[k] = s[k * n * n + a * n + b];
                        if (hasB2) im[k] = s[k * n * n + a * n + b + 1];
                    }
                    SignalFft.Transform(re, im, false);
                    for (var q = 0; q < p; q++)
                    {
                        // split Z = F{u} + i F{v} with the conjugate symmetry of real sequences
                        var qc = (p - q) % p;
                        double zr = re[q], zi = im[q], cr = re[qc], ci = -im[qc];
                        double ur = 0.5 * (zr + cr), ui = 0.5 * (zi + ci);
                        accr[q] += ur * hr[b][q] - ui * hi[b][q];
                        acci[q] += ur * hi[b][q] + ui * hr[b][q];
                        if (!hasB2) continue;
                        double vr = 0.5 * (zi - ci), vi = -0.5 * (zr - cr);
                        accr[q] += vr * hr[b + 1][q] - vi * hi[b + 1][q];
                        acci[q] += vr * hi[b + 1][q] + vi * hr[b + 1][q];
                    }
                }
                SignalFft.Transform(accr, acci, true);
                for (var k = 0; k < t; k++) y[k * n + a] = accr[k];
            }
        }
        for (var i = 0; i < y.Length; i++) y[i] *= d;
        return (y, used);
    }

    /// <summary>
    /// Evaluates Dalal's VV convolution (4.29f), y_k = Δt Σ_j |x_j| R_{x_j}(h_{k−j}). x is T·n values and the impulse
    /// response h = T{e δ} is L·n values from t = 0. Direct sums cost O(T L n); FFTs cost O(n² (T+L) log(T+L)).
    /// </summary>
    public static VVConvolutionResult VVConvolve(double[] x, double[] h, int n, double dt = 1.0, int reference = 0,
        ConvolutionMethod method = ConvolutionMethod.Auto, AntipodalPolicy? antipodal = null,
        double antipodalTolerance = DefaultAntipodalTolerance, double zeroTolerance = 0.0)
    {
        var pd = Decompose(x, n, reference, antipodalTolerance, zeroTolerance);
        var l = CheckSignal(h, n, "h");
        var d = CheckStep(dt);
        var t = pd.Count;
        var used = Resolve(method, t, l);
        var zeroCount = pd.Status.Count(s => s == PolarStatus.Zero);
        var antipodalCount = pd.Status.Count(s => s == PolarStatus.Antipodal);
        if (used == ConvolutionMethod.Fft)
        {
            var (yf, _) = MatrixSequenceConvolve(SimilarityMatrices(pd, antipodal), h, n, d, ConvolutionMethod.Fft);
            return new VVConvolutionResult(yf, zeroCount, antipodalCount, ConvolutionMethod.Fft);
        }
        var rs = ResolvePolicy(pd, antipodal);
        var y = new double[t * n];
        for (var j = 0; j < t; j++)
        {
            if (!rs.Active[j]) continue;
            double c = rs.C[j], s = rs.S[j], mag = pd.Magnitudes[j];
            var b = rs.B.AsSpan(j * n, n);
            var m = Math.Min(l, t - j);
            for (var q = 0; q < m; q++)
            {
                var hv = h.AsSpan(q * n, n);
                var va = hv[reference];
                var vb = Dot(hv, b);
                var k1 = va * (c - 1.0) - vb * s;
                var k2 = va * s + vb * (c - 1.0);
                var o = (j + q) * n;
                for (var i = 0; i < n; i++)
                    y[o + i] += mag * (hv[i] + k2 * b[i] + (i == reference ? k1 : 0.0));
            }
        }
        for (var i = 0; i < y.Length; i++) y[i] *= d;
        return new VVConvolutionResult(y, zeroCount, antipodalCount, ConvolutionMethod.Direct);
    }

    /// <summary>Evaluates the VV convolution at selected output indices only (indices.Length·n values).</summary>
    public static double[] VVConvolveAt(double[] x, double[] h, int n, double dt, int[] indices, int reference = 0,
        AntipodalPolicy? antipodal = null, double antipodalTolerance = DefaultAntipodalTolerance, double zeroTolerance = 0.0)
    {
        ArgumentNullException.ThrowIfNull(indices);
        var t = CheckSignal(x, n, "x");
        var l = CheckSignal(h, n, "h");
        var d = CheckStep(dt);
        if (indices.Any(k => k < 0 || k >= t)) throw new ArgumentException("An output index is out of range.");
        var outv = new double[indices.Length * n];
        for (var q = 0; q < indices.Length; q++)
        {
            var k = indices[q];
            var j0 = Math.Max(0, k - l + 1);
            var xs = x.AsSpan(j0 * n, (k + 1 - j0) * n).ToArray();
            var hs = new double[(k + 1 - j0) * n];
            for (var j = j0; j <= k; j++) Array.Copy(h, (k - j) * n, hs, (j - j0) * n, n);
            var pd = Decompose(xs, n, reference, antipodalTolerance, zeroTolerance);
            var terms = ScaleRotateBatch(pd, hs, antipodal);
            for (var m = 0; m < terms.Length; m++) outv[q * n + m % n] += terms[m];
            for (var i = 0; i < n; i++) outv[q * n + i] *= d;
        }
        return outv;
    }

    // ---------------------------------------------------------------------------------------- planes and spectra
    /// <summary>
    /// Returns Dalal's canonical TOPs e_{2k−1} e_{2k} as ⌈n/2⌉·2·n values. For odd n the last entry is the line (e_n, 0).
    /// </summary>
    public static double[] CanonicalPlanes(int n)
    {
        if (n < 1) throw new ArgumentException("The dimension must be positive.");
        var p = (n + 1) / 2;
        var planes = new double[p * 2 * n];
        for (var k = 0; k < p; k++)
        {
            planes[k * 2 * n + 2 * k] = 1.0;
            if (2 * k + 1 < n) planes[k * 2 * n + n + 2 * k + 1] = 1.0;
        }
        return planes;
    }

    private static int CheckPlanes(double[] planes, int n)
    {
        if (planes.Length % (2 * n) != 0) throw new ArgumentException($"planes must be a (P, 2, {n}) array of (u, w) pairs.");
        if (planes.Any(v => !double.IsFinite(v))) throw new ArgumentException("planes contain NaN or infinity.");
        var p = planes.Length / (2 * n);
        for (var k = 0; k < p; k++)
        {
            var u = planes.AsSpan(k * 2 * n, n);
            var w = planes.AsSpan(k * 2 * n + n, n);
            double nu = Dot(u, u), nw = Dot(w, w), uw = Dot(u, w);
            if (Math.Abs(nu - 1.0) > 1e-9 || Math.Abs(uw) > 1e-9 || !(nw == 0.0 || Math.Abs(nw - 1.0) <= 1e-9))
                throw new ArgumentException($"Plane {k} is not an orthonormal pair (u, w) (w may be zero for a line).");
        }
        return p;
    }

    private static double[] PlanesOrCanonical(double[]? planes, int n)
    {
        if (planes is null) return CanonicalPlanes(n);
        CheckPlanes(planes, n);
        return planes;
    }

    /// <summary>Returns the complex planar components z_p(t_k) = x_k·u_p + i x_k·w_p as a P×T array.</summary>
    public static PlanarArray PlanarComponents(double[] x, int n, double[]? planes = null)
    {
        var t = CheckSignal(x, n, "x");
        var pl = PlanesOrCanonical(planes, n);
        var p = pl.Length / (2 * n);
        var re = new double[p * t];
        var im = new double[p * t];
        for (var q = 0; q < p; q++)
        {
            var u = pl.AsSpan(q * 2 * n, n);
            var w = pl.AsSpan(q * 2 * n + n, n);
            for (var k = 0; k < t; k++)
            {
                var row = x.AsSpan(k * n, n);
                re[q * t + k] = Dot(row, u);
                im[q * t + k] = Dot(row, w);
            }
        }
        return new PlanarArray(re, im, p, t, Array.Empty<double>());
    }

    /// <summary>
    /// Returns the planar spectra X_p(ω) = Σ_k z_p(t_k) e^{−iω t_k} Δt at arbitrary frequencies, as a P×W array. The
    /// phasor e^{−iω t_k} is advanced by a recurrence and re-seeded exactly every 64 samples. With the canonical
    /// planes this is Dalal's (5.19).
    /// </summary>
    public static PlanarArray PlanarSpectra(double[] x, int n, double dt, double t0, double[] omegas, double[]? planes = null)
    {
        ArgumentNullException.ThrowIfNull(omegas);
        var z = PlanarComponents(x, n, planes);
        var d = CheckStep(dt);
        if (!double.IsFinite(t0) || omegas.Any(v => !double.IsFinite(v))) throw new ArgumentException("omegas and t0 must be finite.");
        int t = z.Cols, p = z.Rows, wn = omegas.Length;
        var re = new double[p * wn];
        var im = new double[p * wn];
        var accR = new double[p];
        var accI = new double[p];
        for (var wi = 0; wi < wn; wi++)
        {
            var om = omegas[wi];
            double sc = Math.Cos(om * d), ss = -Math.Sin(om * d), c = 0.0, s = 0.0;
            Array.Clear(accR);
            Array.Clear(accI);
            for (var k = 0; k < t; k++)
            {
                if (k % 64 == 0)
                {
                    var a = -om * (t0 + d * k);
                    c = Math.Cos(a);
                    s = Math.Sin(a);
                }
                for (var q = 0; q < p; q++)
                {
                    double zr = z.Re[q * t + k], zi = z.Im[q * t + k];
                    accR[q] += zr * c - zi * s;
                    accI[q] += zr * s + zi * c;
                }
                var c2 = c * sc - s * ss;
                s = s * sc + c * ss;
                c = c2;
            }
            for (var q = 0; q < p; q++)
            {
                re[q * wn + wi] = accR[q] * d;
                im[q * wn + wi] = accI[q] * d;
            }
        }
        return new PlanarArray(re, im, p, wn, (double[])omegas.Clone());
    }

    /// <summary>
    /// Returns the planar spectra on the DFT grid ω_q = 2π q/(T Δt), in FFT order, computed by FFT. The result is a
    /// P×T array whose Omegas holds the frequencies.
    /// </summary>
    public static PlanarArray PlanarSpectraDft(double[] x, int n, double dt, double t0 = 0.0, double[]? planes = null)
    {
        var z = PlanarComponents(x, n, planes);
        var d = CheckStep(dt);
        int t = z.Cols, p = z.Rows;
        var omegas = SignalFft.FftFrequencies(t, d).Select(f => 2.0 * Math.PI * f).ToArray();
        for (var q = 0; q < p; q++)
        {
            var r = z.Re.AsSpan(q * t, t).ToArray();
            var i = z.Im.AsSpan(q * t, t).ToArray();
            SignalFft.Transform(r, i, false);
            for (var k = 0; k < t; k++)
            {
                var a = -omegas[k] * t0;
                double c = d * Math.Cos(a), s = d * Math.Sin(a);
                z.Re[q * t + k] = r[k] * c - i[k] * s;
                z.Im[q * t + k] = r[k] * s + i[k] * c;
            }
        }
        return new PlanarArray(z.Re, z.Im, p, t, omegas);
    }

    /// <summary>
    /// The inverse of <see cref="PlanarSpectraDft"/>: x_k = Σ_p (u_p Re z_p + w_p Im z_p), returned as T·n values.
    /// It is exact when the planes are orthonormal and together span Rⁿ.
    /// </summary>
    public static double[] PlanarInverseDft(double[] re, double[] im, int t, double dt, double t0, int n, double[]? planes = null)
    {
        ArgumentNullException.ThrowIfNull(re);
        ArgumentNullException.ThrowIfNull(im);
        var pl = PlanesOrCanonical(planes, n);
        var p = pl.Length / (2 * n);
        if (re.Length != p * t || im.Length != p * t) throw new ArgumentException("spectra and planes disagree on the number of planes.");
        var d = CheckStep(dt);
        var omegas = SignalFft.FftFrequencies(t, d).Select(f => 2.0 * Math.PI * f).ToArray();
        var x = new double[t * n];
        for (var q = 0; q < p; q++)
        {
            var r = new double[t];
            var i = new double[t];
            for (var k = 0; k < t; k++)
            {
                var a = omegas[k] * t0;
                double c = Math.Cos(a) / d, s = Math.Sin(a) / d, x0 = re[q * t + k], y0 = im[q * t + k];
                r[k] = x0 * c - y0 * s;
                i[k] = x0 * s + y0 * c;
            }
            SignalFft.Transform(r, i, true);
            for (var k = 0; k < t; k++)
            for (var j = 0; j < n; j++)
                x[k * n + j] += pl[q * 2 * n + j] * r[k] + pl[q * 2 * n + n + j] * i[k];
        }
        return x;
    }

    /// <summary>
    /// Returns Dalal's sandwich transform (5.1) in the plane j = u ∧ w (plane = 2·n values) as W·n vectors:
    /// u Re Z(ω) + w Im Z(ω) + Σ_k x_{⊥,k} Δt. The sandwich rotates the in-plane part by −ω t, by the convention
    /// that e^{−jθ/2} v e^{jθ/2} turns u toward w.
    /// </summary>
    public static double[] SandwichFourierTransform(double[] x, int n, double dt, double t0, double[] plane, double[] omegas)
    {
        ArgumentNullException.ThrowIfNull(plane);
        var t = CheckSignal(x, n, "x");
        if (plane.Length != 2 * n) throw new ArgumentException($"planes must be a (P, 2, {n}) array of (u, w) pairs.");
        CheckPlanes(plane, n);
        var u = plane.AsSpan(0, n).ToArray();
        var w = plane.AsSpan(n, n).ToArray();
        if (Dot(w, w) == 0.0) throw new ArgumentException("The sandwich transform needs a plane (w must be a unit vector).");
        var z = PlanarSpectra(x, n, dt, t0, omegas, plane);
        var dc = new double[n];
        for (var k = 0; k < t; k++)
        {
            var row = x.AsSpan(k * n, n);
            double a = Dot(row, u), b = Dot(row, w);
            for (var j = 0; j < n; j++) dc[j] += row[j] - a * u[j] - b * w[j];
        }
        var outv = new double[omegas.Length * n];
        for (var q = 0; q < omegas.Length; q++)
        for (var j = 0; j < n; j++)
            outv[q * n + j] = z.Re[q] * u[j] + z.Im[q] * w[j] + dc[j] * dt;
        return outv;
    }
}
