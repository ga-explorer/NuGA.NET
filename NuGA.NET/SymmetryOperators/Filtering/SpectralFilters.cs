using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Symmetry;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.SymmetryOperators.Filtering;

using ComplexMatrix = Matrix<Complex>;
using RealMatrix = Matrix<double>;

/// <summary>The best linear filter for a periodic signal in noise, if both have known spectra.</summary>
/// <param name="Operator">The filter. It has the symmetry that both spectra have.</param>
/// <param name="ErrorSpectrum">The spectrum of the error, one matrix for each frequency.</param>
public sealed record WienerFilter(ConvolutionOperator Operator, IReadOnlyList<ComplexMatrix> ErrorSpectrum)
{
    /// <summary>The covariance of the error at one time.</summary>
    public RealMatrix ErrorCovariance => ErrorSpectrum.Aggregate((a, b) => a + b).Real() / ErrorSpectrum.Count;

    /// <summary>The filter S·(S + N)⁻¹ for each frequency, which gives the least mean squared error for the signal.</summary>
    /// <remarks>
    /// The entry m of a spectrum is the DFT Σ R(s)·e^{−2πi·m·s/T} of the covariance R(s) = E[x(t + s)·x(t)ᵀ]. For a balanced signal, the
    /// filter multiplies each cell (sequence, harmonic) by one number between 0 and 1.
    /// </remarks>
    /// <param name="signal">The spectrum S of the signal, one matrix for each of the T frequencies.</param>
    /// <param name="noise">The spectrum N of the noise.</param>
    public static WienerFilter Create(IReadOnlyList<ComplexMatrix> signal, IReadOnlyList<ComplexMatrix> noise)
    {
        var (s, n, period) = (Check(signal), Check(noise), signal.Count);
        if (n.Length != period || n[0].RowCount != s[0].RowCount) throw new ArgumentException("The spectra need the same size.");

        var w = s.Zip(n, (a, b) => a * GetInverse(a + b)).ToArray();
        var taps = Enumerable.Range(0, period).Select(t => w
            .Select((h, m) => h * Complex.FromPolarCoordinates(1.0 / period, 2 * Math.PI * ((long)m * t % period) / period))
            .Aggregate((a, b) => a + b).Real()).ToArray();

        return new WienerFilter(new ConvolutionOperator(taps), s.Zip(w, (a, h) => a - h * a).ToArray());
    }

    private static ComplexMatrix[] Check(IReadOnlyList<ComplexMatrix> spectrum)
    {
        var size = spectrum.Max(s => s.Enumerate().Max(x => x.Magnitude));
        var result = new ComplexMatrix[spectrum.Count];
        for (var m = 0; m < result.Length; m++)
        {
            var (s, mirror) = (spectrum[m], spectrum[(result.Length - m) % result.Length].Conjugate());
            if (s.RowCount != s.ColumnCount || s.RowCount != spectrum[0].RowCount) throw new ArgumentException("A spectrum needs square matrices of the same size.");
            if ((s - s.ConjugateTranspose()).Enumerate().Any(x => !(x.Magnitude <= 1e-9 * size)) || (s - mirror).Enumerate().Any(x => !(x.Magnitude <= 1e-9 * size)))
                throw new ArgumentException("The spectrum of a real signal is Hermitian, and it is conjugate at −m.");

            result[m] = (s + mirror) / 2;
        }

        return result;
    }

    /// <summary>The inverse of a Hermitian matrix on its range.</summary>
    private static ComplexMatrix GetInverse(ComplexMatrix a)
    {
        var evd = ((a + a.ConjugateTranspose()) / 2).Evd(Symmetricity.Hermitian);
        var (values, v) = (evd.EigenValues.Select(x => x.Real).ToArray(), evd.EigenVectors);
        var limit = 1e-13 * values.Max(Math.Abs);

        return v * ComplexMatrix.Build.Diagonal(values.Select(x => (Complex)(Math.Abs(x) > limit ? 1 / x : 0)).ToArray()) * v.ConjugateTranspose();
    }

    /// <summary>The spectrum of the signal H·x of a stable system x′ = F·x + w at the frequencies m/T.</summary>
    /// <param name="matrix">The matrix F.</param>
    /// <param name="noise">The covariance of w.</param>
    /// <param name="period">The number T of frequencies.</param>
    /// <param name="measurementMatrix">The matrix H, or null for the state itself.</param>
    public static IReadOnlyList<ComplexMatrix> GetStateSpaceSpectrum(RealMatrix matrix, Covariance noise, int period, RealMatrix? measurementMatrix = null)
    {
        var (f, one, root) = (matrix.ToComplex(), ComplexMatrix.Build.DenseIdentity(matrix.RowCount), noise.Matrix.ToComplex());

        return Enumerable.Range(0, period).Select(m =>
        {
            var a = (one - Complex.FromPolarCoordinates(1, -2 * Math.PI * m / period) * f).Inverse();
            if (measurementMatrix is not null) a = measurementMatrix.ToComplex() * a;

            return a * root * a.ConjugateTranspose();
        }).ToArray();
    }
}

/// <summary>The transfer matrices of a filter in its steady state.</summary>
/// <remarks>
/// The frequencies are angles in radians for each step. The input is the measurement z, and the output is the state.
/// </remarks>
public sealed class SteadyResponse
{
    private readonly ComplexMatrix _matrix;
    private readonly ComplexMatrix _gain;
    private readonly ComplexMatrix _loop;
    private readonly ComplexMatrix _smootherGain;
    private readonly ComplexMatrix _one;

    /// <summary>The responses of the filter for a system.</summary>
    /// <exception cref="ArgumentException">The filter has no stable steady state.</exception>
    public SteadyResponse(FilterStep step)
    {
        (Step, SteadyState) = (step, step.GetSteadyState());
        if (!SteadyState.IsStable) throw new ArgumentException("The filter has no stable steady state.");

        (_matrix, _gain, _one) = (step.Matrix.ToComplex(), SteadyState.Gain.ToComplex(), ComplexMatrix.Build.DenseIdentity(step.Dimension));
        _loop = (_one - _gain * step.MeasurementMatrix.ToComplex()) * _matrix;
        _smootherGain = new Conditioning(SteadyState.Estimate, step.Matrix, step.Noise).GetGain().ToComplex();
    }

    /// <summary>The system.</summary>
    public FilterStep Step { get; }

    /// <summary>The covariances and the gain.</summary>
    public SteadyState SteadyState { get; }

    /// <summary>From z to the estimate that uses the measurements up to the same time.</summary>
    public ComplexMatrix GetFilter(double angle) => (_one - Complex.FromPolarCoordinates(1, -angle) * _loop).Solve(_gain);

    /// <summary>From z to the estimate of the state that uses the measurements before its time.</summary>
    public ComplexMatrix GetPrediction(double angle) => Complex.FromPolarCoordinates(1, -angle) * (_matrix * GetFilter(angle));

    /// <summary>
    /// From z to the estimate that uses all measurements before and after. For a stable F it is the <see cref="WienerFilter"/>.
    /// </summary>
    public ComplexMatrix GetSmoother(double angle)
        => (_one - Complex.FromPolarCoordinates(1, angle) * _smootherGain).Solve((_one - _smootherGain * _matrix) * GetFilter(angle));

    /// <summary>
    /// The blocks of T·H, the response of the estimate to the true state, for each mode of a symmetry of the system.
    /// </summary>
    /// <remarks>
    /// The block of a mode maps its coordinates (<see cref="Mode.Analysis"/>) of the oscillating state to the ones of the estimate.
    /// Positive and negative frequencies together describe a complex mode, as positive and negative sequences do.
    /// </remarks>
    /// <param name="response">A result of the other methods.</param>
    /// <param name="modes">The modes of the symmetry of the state.</param>
    public IReadOnlyList<ComplexMatrix> GetModeBlocks(ComplexMatrix response, ModeDecomposition modes)
    {
        var t = response * Step.MeasurementMatrix.ToComplex();

        return modes.Modes.Select(m => m.GetBlock(t.Real()) + Complex.ImaginaryOne * m.GetBlock(t.Imaginary())).ToArray();
    }
}
