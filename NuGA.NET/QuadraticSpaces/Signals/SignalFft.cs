namespace NuGA.NET.QuadraticSpaces.Signals;

/// <summary>
/// Discrete Fourier transforms used by <see cref="VectorSignals"/>. They follow numpy.fft.fft and ifft: the
/// forward transform is X_q = Σ_k x_k e^{−2πi qk/N}, and the inverse is divided by N.
/// <para>
/// Power-of-two lengths use an iterative radix-2 transform whose twiddles are evaluated directly, not by
/// recurrence. Other lengths use Bluestein's chirp-z algorithm, with the chirp phase reduced exactly
/// (k² mod 2N) before the sine and cosine are taken. This is the same algorithm as NuGA-Rust's kernels::fft,
/// so both ports agree with NuGApy to rounding.
/// </para>
/// </summary>
public static class SignalFft
{
    /// <summary>The smallest power of two that is at least m (1 for m ≤ 1).</summary>
    public static int NextPowerOfTwo(int m)
    {
        var p = 1;
        while (p < m) p <<= 1;
        return p;
    }

    private static void Radix2(double[] re, double[] im, bool inverse)
    {
        var n = re.Length;
        if (n <= 1) return;
        for (int i = 1, j = 0; i < n; i++)
        {
            var bit = n >> 1;
            while ((j & bit) != 0) { j ^= bit; bit >>= 1; }
            j |= bit;
            if (i < j)
            {
                (re[i], re[j]) = (re[j], re[i]);
                (im[i], im[j]) = (im[j], im[i]);
            }
        }
        var sign = inverse ? 1.0 : -1.0;
        var half = n / 2;
        var wr = new double[half];
        var wi = new double[half];
        for (var k = 0; k < half; k++)
        {
            var a = 2.0 * Math.PI * k / n;
            wr[k] = Math.Cos(a);
            wi[k] = sign * Math.Sin(a);
        }
        for (var len = 2; len <= n; len <<= 1)
        {
            var step = n / len;
            var h = len / 2;
            for (var start = 0; start < n; start += len)
            for (var k = 0; k < h; k++)
            {
                double c = wr[k * step], s = wi[k * step];
                int a = start + k, b = start + k + h;
                var tr = re[b] * c - im[b] * s;
                var ti = re[b] * s + im[b] * c;
                re[b] = re[a] - tr;
                im[b] = im[a] - ti;
                re[a] += tr;
                im[a] += ti;
            }
        }
    }

    private static void Bluestein(double[] re, double[] im, bool inverse)
    {
        var n = re.Length;
        var m = NextPowerOfTwo(2 * n - 1);
        var sign = inverse ? 1.0 : -1.0;
        var twoN = (ulong)(2 * n);
        var cr = new double[n];
        var ci = new double[n];
        for (var k = 0; k < n; k++)
        {
            var q = (double)((ulong)k * (ulong)k % twoN);
            var a = Math.PI * q / n;
            cr[k] = Math.Cos(a);
            ci[k] = sign * Math.Sin(a);
        }
        var ar = new double[m];
        var ai = new double[m];
        for (var k = 0; k < n; k++)
        {
            ar[k] = re[k] * cr[k] - im[k] * ci[k];
            ai[k] = re[k] * ci[k] + im[k] * cr[k];
        }
        var br = new double[m];
        var bi = new double[m];
        br[0] = cr[0];
        bi[0] = -ci[0];
        for (var k = 1; k < n; k++)
        {
            br[k] = cr[k]; bi[k] = -ci[k];
            br[m - k] = cr[k]; bi[m - k] = -ci[k];
        }
        Radix2(ar, ai, false);
        Radix2(br, bi, false);
        for (var k = 0; k < m; k++)
        {
            var x = ar[k] * br[k] - ai[k] * bi[k];
            var y = ar[k] * bi[k] + ai[k] * br[k];
            ar[k] = x;
            ai[k] = y;
        }
        Radix2(ar, ai, true);
        var invM = 1.0 / m;
        for (var k = 0; k < n; k++)
        {
            double x = ar[k] * invM, y = ai[k] * invM;
            re[k] = x * cr[k] - y * ci[k];
            im[k] = x * ci[k] + y * cr[k];
        }
    }

    /// <summary>In-place DFT of any length; <paramref name="inverse"/> gives numpy.fft.ifft (divided by the length).</summary>
    public static void Transform(double[] re, double[] im, bool inverse)
    {
        ArgumentNullException.ThrowIfNull(re);
        ArgumentNullException.ThrowIfNull(im);
        if (re.Length != im.Length) throw new ArgumentException("Real and imaginary parts differ in length.");
        var n = re.Length;
        if (n <= 1) return;
        if ((n & (n - 1)) == 0) Radix2(re, im, inverse);
        else Bluestein(re, im, inverse);
        if (!inverse) return;
        var s = 1.0 / n;
        for (var k = 0; k < n; k++) { re[k] *= s; im[k] *= s; }
    }

    /// <summary>numpy.fft.fftfreq(n, d): sample frequencies (cycles per unit) in FFT order.</summary>
    public static double[] FftFrequencies(int n, double d)
    {
        var f = new double[n];
        var nd = n * d;
        var positive = (n + 1) / 2;
        for (var q = 0; q < n; q++) f[q] = (q < positive ? q : q - n) / nd;
        return f;
    }
}
