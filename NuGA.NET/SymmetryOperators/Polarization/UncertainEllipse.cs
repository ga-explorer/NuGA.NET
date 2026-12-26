using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Filtering;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.SymmetryOperators.Polarization;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// The ellipse that Re(z·e^{iθ}) runs through for growing θ, with the errors of its shape and position.
/// </summary>
/// <remarks>
/// <para>
/// The ellipse is a·cos(θ + φ)·u + b·sin(θ + φ)·v with the semi-axes a ≥ b and orthonormal vectors u and v, so the point turns from u to
/// v. The deviations are of first order in the errors. Some values are not defined for a circle or a line, and their deviations are
/// infinite:
/// </para>
/// <para>For a circle, the direction u in the plane and the phase φ are arbitrary, see <see cref="HasAxes"/>.</para>
/// <para>For a line, the plane and the sense of the rotation are arbitrary, see <see cref="HasPlane"/>.</para>
/// </remarks>
public sealed class UncertainEllipse
{
    private readonly Covariance _covariance;
    private readonly RealVector? _turn;
    private readonly RealVector? _phaseChange;
    private readonly RealMatrix _majorTilt;
    private readonly RealMatrix? _minorTilt;

    /// <summary>The ellipse of a phasor.</summary>
    /// <param name="phasor">The phasor z.</param>
    /// <param name="covariance">The covariance of the numbers (Re z, Im z).</param>
    /// <param name="limit">
    /// The number of standard deviations from which on the ellipse is different from a circle or a line.
    /// </param>
    public UncertainEllipse(IReadOnlyList<Complex> phasor, Covariance covariance, double limit = 3)
    {
        var n = phasor.Count;
        if (n < 2) throw new ArgumentException("An ellipse needs at least two dimensions.");
        if (covariance.Dimension != 2 * n) throw new ArgumentException("The covariance needs two coordinates for each entry of the phasor.");
        if (phasor.All(x => x == Complex.Zero)) throw new ArgumentException("The phasor is zero.");

        (Phasor, _covariance) = (phasor.ToArray(), covariance);
        var square = phasor.Aggregate(Complex.Zero, (sum, x) => sum + x * x);
        Phase = square.Magnitude > 1e-14 * phasor.Sum(x => x.Real * x.Real + x.Imaginary * x.Imaginary) ? 0.5 * square.Phase : 0;
        var w = phasor.Select(x => x * Complex.FromPolarCoordinates(1, -Phase)).ToArray();
        if (w.Max(x => x.Real) < -w.Min(x => x.Real))
        {
            Phase += Phase <= 0 ? Math.PI : -Math.PI;
            w = w.Select(x => -x).ToArray();
        }

        var (cosine, sine) = (DenseVector.Create(n, i => w[i].Real), DenseVector.Create(n, i => -w[i].Imaginary));
        (SemiMajor, SemiMinor) = (cosine.L2Norm(), sine.L2Norm());
        MajorAxis = cosine / SemiMajor;
        if (SemiMinor <= 1e-14 * SemiMajor)
        {
            // Any direction will do for a line.
            SemiMinor = 0;
            sine = DenseVector.Create(n, i => i == MajorAxis.AbsoluteMinimumIndex() ? 1 : 0);
        }

        MinorAxis = (sine / sine.L2Norm() - MajorAxis * (MajorAxis * sine) / sine.L2Norm()).Normalize(2);
        var (a, b, u, v) = (SemiMajor, SemiMinor, MajorAxis, MinorAxis);

        // The parts of dw = e^{−iφ}·dz along u, v and the normal directions, as functions of (Re dz, Im dz).
        var (sin, cos) = Math.SinCos(Phase);
        RealVector Real(RealVector x) => DenseVector.Create(2 * n, i => i < n ? cos * x[i] : sin * x[i - n]);
        RealVector Imaginary(RealVector x) => DenseVector.Create(2 * n, i => i < n ? -sin * x[i] : cos * x[i - n]);

        var (major, minor) = (Real(u), -Imaginary(v));
        AxesCovariance = covariance.Map(DenseMatrix.OfRowVectors(major, minor));
        HasAxes = a - b > limit * GetDeviation(major - minor);
        HasPlane = b > limit * GetDeviation(minor);
        if (HasAxes)
        {
            var (across, along, size) = (Real(v), Imaginary(u), a * a - b * b);
            (_turn, _phaseChange) = ((a * across - b * along) / size, (a * along - b * across) / size);
        }

        RealVector[] rest = n == 3
            ? [Normal]
            : [.. DenseMatrix.OfColumnVectors(u, v).SafeSvd().U.EnumerateColumns().Skip(2)];
        _majorTilt = rest.Length == 0 ? new DenseMatrix(0, 2 * n) : DenseMatrix.OfRowVectors(rest.Select(x => Real(x) / a));
        _minorTilt = !HasPlane ? null : rest.Length == 0 ? _majorTilt : DenseMatrix.OfRowVectors(rest.Select(x => -Imaginary(x) / b));
    }

    private double GetDeviation(RealVector row) => _covariance.Map(row.ToRowMatrix()).Deviations[0];

    /// <summary>The phasor z.</summary>
    public IReadOnlyList<Complex> Phasor { get; }

    /// <summary>The larger semi-axis a.</summary>
    public double SemiMajor { get; }

    /// <summary>The smaller semi-axis b.</summary>
    public double SemiMinor { get; }

    /// <summary>The phase φ.</summary>
    public double Phase { get; }

    /// <summary>The unit vector u of the larger semi-axis.</summary>
    public RealVector MajorAxis { get; }

    /// <summary>The unit vector v of the smaller semi-axis. The point turns from u to v.</summary>
    public RealVector MinorAxis { get; }

    /// <summary>The covariance of (a, b).</summary>
    public Covariance AxesCovariance { get; }

    /// <summary>False if the ellipse cannot be distinguished from a circle.</summary>
    public bool HasAxes { get; }

    /// <summary>False if the ellipse cannot be distinguished from a line.</summary>
    public bool HasPlane { get; }

    /// <summary>The standard deviation of a.</summary>
    public double SemiMajorDeviation => AxesCovariance.Deviations[0];

    /// <summary>The standard deviation of b.</summary>
    public double SemiMinorDeviation => AxesCovariance.Deviations[1];

    /// <summary>The standard deviation of φ in radians.</summary>
    public double PhaseDeviation => _phaseChange is null ? double.PositiveInfinity : GetDeviation(_phaseChange);

    /// <summary>The standard deviation of the angle of u in the plane, in radians.</summary>
    public double DirectionDeviation => _turn is null ? double.PositiveInfinity : GetDeviation(_turn);

    /// <summary>
    /// The largest standard deviations of the angles by which u and v leave the plane, in radians. In two dimensions they are zero.
    /// </summary>
    public (double Major, double Minor) TiltDeviations => Phasor.Count == 2 ? (0, 0) : (GetSize(_majorTilt), GetSize(_minorTilt));

    private double GetSize(RealMatrix? tilt)
    {
        if (tilt is null) return double.PositiveInfinity;

        var root = _covariance.Map(tilt).Root;

        return root.ColumnCount == 0 ? 0 : root.L2Norm();
    }

    /// <summary>In three dimensions, the unit vector around which the point turns counterclockwise.</summary>
    public RealVector Normal => Phasor.Count == 3
        ? DenseVector.Create(3, i => MajorAxis[(i + 1) % 3] * MinorAxis[(i + 2) % 3] - MajorAxis[(i + 2) % 3] * MinorAxis[(i + 1) % 3])
        : throw new InvalidOperationException("A plane has one normal vector only in three dimensions.");

    /// <summary>The covariance of <see cref="Normal"/>.</summary>
    /// <exception cref="InvalidOperationException">The plane is not defined.</exception>
    public Covariance NormalCovariance => Phasor.Count == 3 && _minorTilt is not null
        ? _covariance.Map(-(MajorAxis.ToColumnMatrix() * _majorTilt) - MinorAxis.ToColumnMatrix() * _minorTilt)
        : throw new InvalidOperationException("The normal vector is not defined.");

    /// <summary>In two dimensions, +1 if the point turns counterclockwise and −1 if it turns clockwise.</summary>
    public int Sense => Phasor.Count == 2
        ? MajorAxis[0] * MinorAxis[1] - MajorAxis[1] * MinorAxis[0] > 0 ? 1 : -1
        : throw new InvalidOperationException("The sense of a rotation has a sign only in two dimensions.");

    /// <summary>In two dimensions, the probability that <see cref="Sense"/> is right.</summary>
    public double SenseProbability => SemiMinorDeviation switch
    {
        0 => SemiMinor > 0 ? 1 : 0.5,
        var d => MathNet.Numerics.Distributions.Normal.CDF(0, 1, SemiMinor / d)
    };

    /// <inheritdoc />
    public override string ToString() => $"UncertainEllipse(a = {SemiMajor:g6} ± {SemiMajorDeviation:g2}, b = {SemiMinor:g6} ± {SemiMinorDeviation:g2})";
}
