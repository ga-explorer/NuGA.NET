using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Signals;

namespace NuGA.NET.SymmetryOperators.Symmetry;

/// <summary>
/// SU(2) acting on m polarization-multiplexed Jones vectors, ℂ² ⊗ ℂᵐ realified to ℝ^{4m}. The group is compact and
/// connected; its Lie-algebra generators are the realified iσx, iσy, iσz on every mode. The Haar average equals
/// the average over the finite subgroup Q₈ = ⟨iσx, iσy⟩, because Q₈ spans the same algebra (the quaternions) and so
/// has the same commutant (Theorem 13, proof). Theorem 2 then identifies that average with the orthogonal
/// projection onto M_m(ℍ).
/// </summary>
public sealed class SpecialUnitaryPolarizationGroup : ISymmetryGroup
{
    private readonly FiniteMatrixGroup _quaternionGroup;

    /// <summary>SU(2) on <paramref name="modes"/> Jones vectors.</summary>
    public SpecialUnitaryPolarizationGroup(int modes = 1)
    {
        if (modes < 1) throw new ArgumentOutOfRangeException(nameof(modes));
        Modes = modes;
        Dimension = 4 * modes;
        Name = modes == 1 ? "SU(2) on ℝ⁴" : $"SU(2) on ℝ⁴ ⊗ ℝ^{modes}";
        Generators = DualPolarizationSymmetry.Pauli().Select(s => DualPolarizationSymmetry.OnModes(Complex.ImaginaryOne * s, modes)).ToList();
        _quaternionGroup = DualPolarizationSymmetry.QuaternionGroup(modes);
    }

    /// <summary>Number of polarization-multiplexed modes m.</summary>
    public int Modes { get; }

    /// <inheritdoc />
    public string Name { get; }

    /// <inheritdoc />
    public int Dimension { get; }

    /// <inheritdoc />
    public IReadOnlyList<Matrix<double>> Generators { get; }

    /// <inheritdoc />
    public Matrix<double> Average(Matrix<double> a) => _quaternionGroup.Average(a);
}

/// <summary>
/// Theorem 13 (polarization-independent operators are quaternionic), §19.3 of v5.
/// <para>
/// A dual-polarization signal has a Jones vector (Ex, Ey) ∈ ℂ² ≅ ℝ⁴, realified as (Re Ex, Re Ey, Im Ex, Im Ey).
/// Lossless polarization transformations (birefringence, rotation) act as SU(2). Polarization-independent
/// processing means commuting with SU(2), or with its finite subgroup Q₈ = {±1, ±iσx, ±iσy, ±iσz}.
/// </para>
/// <para>
/// (a) ℂ² is an irreducible real representation of SU(2) (and of Q₈) of quaternionic type. Its real commutant is ℍ,
/// spanned by I, the common phase rotation i (E ↦ jE), the antilinear map 𝐣: (Ex, Ey) ↦ (−Ēy, Ēx), and 𝐤 = i𝐣.
/// They satisfy i² = 𝐣² = 𝐤² = −I and i𝐣 = −𝐣i.
/// </para>
/// <para>
/// (b) On m modes End_{SU(2)}(ℂ² ⊗ ℝᵐ) ≅ M_m(ℍ), dimension 4m². Adding a common phase symmetry U(1)
/// (SU(2) × U(1) = U(2)) removes 𝐣 and 𝐤 and leaves ℂ (M_m(ℂ), dimension 2m²).
/// </para>
/// <para>
/// (c) With time shifts, on real passband signals the complex structure i is the Hilbert transform (Theorem 4), so a
/// time-invariant operator of the class commutes with i. Its 𝐣 and 𝐤 parts anticommute with i and therefore
/// vanish: time-invariant polarization-independent operators are complex scalar filters. The quaternionic
/// (conjugate-linear) part needs time-varying processing, such as optical phase conjugation.
/// </para>
/// </summary>
public static class DualPolarizationSymmetry
{
    /// <summary>The Pauli matrices σx, σy, σz.</summary>
    public static IReadOnlyList<Matrix<Complex>> Pauli() =>
    [
        Matrix<Complex>.Build.DenseOfArray(new Complex[,] { { 0, 1 }, { 1, 0 } }),
        Matrix<Complex>.Build.DenseOfArray(new Complex[,] { { 0, -Complex.ImaginaryOne }, { Complex.ImaginaryOne, 0 } }),
        Matrix<Complex>.Build.DenseOfArray(new Complex[,] { { 1, 0 }, { 0, -1 } }),
    ];

    /// <summary>
    /// The realification of I_m ⊗ g for a 2 × 2 complex g acting on every mode. Complex index mode · 2 + polarization;
    /// real index (Re | Im) · 2m + mode · 2 + polarization, as in <see cref="PhasorVector.ToRealified"/>.
    /// </summary>
    public static Matrix<double> OnModes(Matrix<Complex> g, int modes = 1) =>
        LinearAlgebraKernels.Realify(Matrix<Complex>.Build.DenseIdentity(modes).KroneckerProduct(g));

    /// <summary>The quaternion group Q₈ = ⟨iσx, iσy⟩ on m modes (order 8).</summary>
    public static FiniteMatrixGroup QuaternionGroup(int modes = 1)
    {
        var p = Pauli();
        var name = modes == 1 ? "Q8 on ℝ⁴" : $"Q8 on ℝ⁴ ⊗ ℝ^{modes}";
        return new FiniteMatrixGroup(name,
            [OnModes(Complex.ImaginaryOne * p[0], modes), OnModes(Complex.ImaginaryOne * p[1], modes)]);
    }

    /// <summary>SU(2) on m modes; commutant M_m(ℍ), dimension 4m².</summary>
    public static SpecialUnitaryPolarizationGroup SpecialUnitary(int modes = 1) => new(modes);

    /// <summary>U(2) = SU(2) × U(1) on m modes; commutant M_m(ℂ), dimension 2m².</summary>
    public static ProductGroup Unitary(int modes = 1) =>
        new(SpecialUnitary(modes), SymmetryGroups.QuarterTurn(2 * modes), modes == 1 ? "U(2) on ℝ⁴" : $"U(2) on ℝ⁴ ⊗ ℝ^{modes}");

    /// <summary>A Haar-random element of SU(2): [[a + jb, −c + jd], [c + jd, a − jb]] for a uniform unit quaternion (a, b, c, d).</summary>
    public static Matrix<Complex> RandomSu2(Random rng)
    {
        var q = Enumerable.Range(0, 4).Select(_ => PeriodicVectorSignal.NextGaussian(rng)).ToArray();
        var norm = Math.Sqrt(q.Sum(v => v * v));
        var (a, b, c, d) = (q[0] / norm, q[1] / norm, q[2] / norm, q[3] / norm);
        return Matrix<Complex>.Build.DenseOfArray(new Complex[,]
        {
            { new(a, b), new(-c, d) },
            { new(c, d), new(a, -b) },
        });
    }

    /// <summary>The common phase rotation i: E ↦ jE (the quarter-turn J on ℝ⁴).</summary>
    public static Matrix<double> UnitI => PhasorVector.J(2);

    /// <summary>
    /// The antilinear unit 𝐣: (Ex, Ey) ↦ (−Ēy, Ēx). In realified coordinates:
    /// Re x ← −Re y, Re y ← Re x, Im x ← Im y, Im y ← −Im x.
    /// </summary>
    public static Matrix<double> UnitJ
    {
        get
        {
            var m = Matrix<double>.Build.Dense(4, 4);
            m[0, 1] = -1;
            m[1, 0] = 1;
            m[2, 3] = 1;
            m[3, 2] = -1;
            return m;
        }
    }

    /// <summary>𝐤 = i𝐣 (also antilinear).</summary>
    public static Matrix<double> UnitK => UnitI * UnitJ;

    /// <summary>The basis I, i, 𝐣, 𝐤 of the commutant ℍ of SU(2) on ℝ⁴ (mutually Frobenius-orthogonal, each of norm 2).</summary>
    public static IReadOnlyList<Matrix<double>> QuaternionBasis() =>
        [Matrix<double>.Build.DenseIdentity(4), UnitI, UnitJ, UnitK];

    /// <summary>
    /// The quaternion (a, b, c, d) with a·I + b·i + c·𝐣 + d·𝐤 = 𝒫_SU(2)(A) for a 4 × 4 operator A: the transfer object of
    /// one Jones mode (coefficients ⟨E, A⟩_F / 4).
    /// </summary>
    public static (double A, double B, double C, double D) Quaternion(Matrix<double> a)
    {
        if (a.RowCount != 4 || a.ColumnCount != 4) throw new ArgumentException("A must be 4 × 4.", nameof(a));
        var basis = QuaternionBasis();
        double C(int i) => LinearAlgebraKernels.FrobeniusInner(basis[i], a) / 4;
        return (C(0), C(1), C(2), C(3));
    }

    /// <summary>The operator a·I + b·i + c·𝐣 + d·𝐤.</summary>
    public static Matrix<double> FromQuaternion(double a, double b, double c, double d)
    {
        var basis = QuaternionBasis();
        return a * basis[0] + b * basis[1] + c * basis[2] + d * basis[3];
    }

    /// <summary>
    /// Theorem 13(c): the SU(2) generators on real two-channel signals of period T (layout t · 2 + polarization), with the
    /// complex structure i realized by the Hilbert transform H: iσx ↦ H ⊗ σx, iσy ↦ I ⊗ [[0, 1], [−1, 0]],
    /// iσz ↦ H ⊗ σz. Together with the time shift (see <see cref="SymmetryGroups.TimeShift"/>) the commutant is the
    /// complex scalar filters (dimension T + 1 for odd T: two per positive harmonic, two at DC), and every member
    /// commutes with H: the 𝐣 and 𝐤 parts vanish.
    /// </summary>
    public static IReadOnlyList<Matrix<double>> PassbandGenerators(int period)
    {
        var h = Operators.HilbertTransform.ScalarMatrix(period);
        var id = Matrix<double>.Build.DenseIdentity(period);
        var sx = Matrix<double>.Build.DenseOfArray(new double[,] { { 0, 1 }, { 1, 0 } });
        var isy = Matrix<double>.Build.DenseOfArray(new double[,] { { 0, 1 }, { -1, 0 } });
        var sz = Matrix<double>.Build.DenseOfArray(new double[,] { { 1, 0 }, { 0, -1 } });
        return [h.KroneckerProduct(sx), id.KroneckerProduct(isy), h.KroneckerProduct(sz)];
    }

    /// <summary>Theorem 13(c): dim of the time-invariant SU(2) class on real two-channel signals of odd period T, T + 1.</summary>
    public static int PredictedTimeInvariantClassDimension(int period) =>
        period % 2 == 1 ? period + 1 : throw new ArgumentException("Use an odd period (no Nyquist bin).", nameof(period));

    /// <summary>Theorem 1 for SU(2) on m modes: one quaternionic irreducible (dim 4) of multiplicity m, dim = 4m².</summary>
    public static IReadOnlyList<IsotypicComponent> Decomposition(int modes = 1) =>
        [new IsotypicComponent("Jones space ℂ²", IrreducibleType.Quaternionic, 4, modes)];
}
