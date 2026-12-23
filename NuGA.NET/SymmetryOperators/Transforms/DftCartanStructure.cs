using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;

namespace NuGA.NET.SymmetryOperators.Transforms;

/// <summary>The four eigenvalues 1, −1, −j, j of the unitary DFT (Theorem 7, Theorem 11).</summary>
public enum DftEigenvalue
{
    /// <summary>λ = 1, Hartley/reversal signature (H, R) = (1, 1).</summary>
    One,

    /// <summary>λ = −1, (H, R) = (−1, 1).</summary>
    MinusOne,

    /// <summary>λ = −j, (H, R) = (1, −1).</summary>
    MinusJ,

    /// <summary>λ = j, (H, R) = (−1, −1).</summary>
    J,
}

/// <summary>
/// Theorem 11 (Cartan structure of the N-point DFT rotor), §18 of v5, with Corollaries 11.1 and 11.2.
/// <para>
/// (a) Hartley–reversal form. With the normalized Hartley matrix H (entries cas(2πkl/N)/√N, cas θ = cos θ + sin θ)
/// and the reversal R ((Ru)ᵢ = u₋ᵢ): H² = R² = I, HR = RH, F² = R, H = ½[(1 + j)F + (1 − j)F³], and
/// F = exp(jK), K = (π/4)(I + R − 2H), a real symmetric logarithm with eigenvalues 0, π, −π/2, π/2.
/// </para>
/// <para>
/// (b) Real spectral projectors. P₁ = ¼(I + H)(I + R), P₋₁ = ¼(I − H)(I + R), P₋ⱼ = ¼(I + H)(I − R),
/// Pⱼ = ¼(I − H)(I − R). Their traces are the McClellan–Parks multiplicities, and every DFT eigenspace has a real
/// orthonormal basis.
/// </para>
/// <para>
/// (c) Eigenblades. B_λ = Σ (P_λ)_kl e_k ∧ ē_l, as a matrix [[0, −P_λ], [P_λ, 0]], and the generator
/// B_N = π B₋₁ + (π/2)(Bⱼ − B₋ⱼ) = [[0, −K], [K, 0]] with Q_N = exp(B_N). None of this needs an eigenvector.
/// </para>
/// <para>
/// (d) Closed rotor. S_N = I₋₁ · Π_{i∈j}(1 − bᵢ)/√2 · Π_{i∈−j}(1 + bᵢ)/√2; see <see cref="SpinLift"/> for a
/// matrix check of this formula.
/// </para>
/// <para>
/// (e) Other branches. Any logarithm Σ θ_λ P_λ gives the eigenvector-free fractional path Fᵗ = Σ e^{jtθ_λ} P_λ.
/// Besides K, the branch K′ = (π/4)(2HR − I − R), with angles 0, −π, −π/2, π/2, is the one of [4], eq. (38).
/// </para>
/// <para>
/// Corollary 11.1: the real commutant of Q_N has dimension (2m₁)² + (2m₋₁)² + 2(mⱼ + m₋ⱼ)².
/// Corollary 11.2: the spin lift has scalar part 0 and S_N⁴ = (−1)^{mⱼ + m₋ⱼ}, so its period is 8 when
/// N ≡ 0 or 3 (mod 4) and 4 when N ≡ 1 or 2 (mod 4). This corrects v4, which stated period 8 for every N.
/// </para>
/// </summary>
public sealed class DftCartanStructure
{
    private readonly Dictionary<DftEigenvalue, Matrix<double>> _projectors = new();

    /// <summary>Build the structure for N ≥ 2.</summary>
    public DftCartanStructure(int n)
    {
        if (n < 2) throw new ArgumentOutOfRangeException(nameof(n));
        Size = n;
        Dft = UnitaryDft.Matrix(n);
        Hartley = HartleyMatrix(n);
        Reversal = ReversalMatrix(n);
        var id = Matrix<double>.Build.DenseIdentity(n);
        Logarithm = (Math.PI / 4) * (id + Reversal - 2 * Hartley);
        AlternativeLogarithm = (Math.PI / 4) * (2 * Hartley * Reversal - id - Reversal);

        foreach (var lambda in AllEigenvalues)
        {
            var (h, r) = Signature(lambda);
            _projectors[lambda] = 0.25 * (id + h * Hartley) * (id + r * Reversal);
        }
    }

    /// <summary>The eigenvalues in the order 1, −1, −j, j.</summary>
    public static IReadOnlyList<DftEigenvalue> AllEigenvalues { get; } =
        [DftEigenvalue.One, DftEigenvalue.MinusOne, DftEigenvalue.MinusJ, DftEigenvalue.J];

    /// <summary>N.</summary>
    public int Size { get; }

    /// <summary>The unitary DFT F_N, entries e^{−j2πkl/N}/√N.</summary>
    public Matrix<Complex> Dft { get; }

    /// <summary>The normalized Hartley matrix H_N, entries cas(2πkl/N)/√N.</summary>
    public Matrix<double> Hartley { get; }

    /// <summary>The reversal permutation R_N, (Ru)ᵢ = u₋ᵢ mod N.</summary>
    public Matrix<double> Reversal { get; }

    /// <summary>K_N = (π/4)(I + R − 2H), the principal real symmetric logarithm: F = exp(jK) (Theorem 11(a)).</summary>
    public Matrix<double> Logarithm { get; }

    /// <summary>K′_N = (π/4)(2HR − I − R), angles 0, −π, −π/2, π/2 (Theorem 11(e), [4] eq. (38)).</summary>
    public Matrix<double> AlternativeLogarithm { get; }

    /// <summary>H_N with entries cas(2πkl/N)/√N.</summary>
    public static Matrix<double> HartleyMatrix(int n)
    {
        var s = 1.0 / Math.Sqrt(n);
        return Matrix<double>.Build.Dense(n, n, (k, l) =>
        {
            var a = 2 * Math.PI * ((long)k * l % n) / n;
            return s * (Math.Cos(a) + Math.Sin(a));
        });
    }

    /// <summary>R_N with (Ru)ᵢ = u₋ᵢ mod N (fixes index 0 and reverses the phase order).</summary>
    public static Matrix<double> ReversalMatrix(int n) =>
        Matrix<double>.Build.Dense(n, n, (i, j) => j == LinearAlgebraKernels.Mod(-i, n) ? 1.0 : 0.0);

    /// <summary>The complex eigenvalue λ.</summary>
    public static Complex Value(DftEigenvalue lambda) => lambda switch
    {
        DftEigenvalue.One => Complex.One,
        DftEigenvalue.MinusOne => -Complex.One,
        DftEigenvalue.MinusJ => -Complex.ImaginaryOne,
        _ => Complex.ImaginaryOne,
    };

    /// <summary>The rotation angle θ_λ of the branch K (0, π, −π/2, π/2) or of K′ (0, −π, −π/2, π/2).</summary>
    public static double Angle(DftEigenvalue lambda, bool alternativeBranch = false) => lambda switch
    {
        DftEigenvalue.One => 0,
        DftEigenvalue.MinusOne => alternativeBranch ? -Math.PI : Math.PI,
        DftEigenvalue.MinusJ => -Math.PI / 2,
        _ => Math.PI / 2,
    };

    /// <summary>The values (H, R) take on the eigenspace of λ; this pair separates the four eigenspaces.</summary>
    public static (int Hartley, int Reversal) Signature(DftEigenvalue lambda) => lambda switch
    {
        DftEigenvalue.One => (1, 1),
        DftEigenvalue.MinusOne => (-1, 1),
        DftEigenvalue.MinusJ => (1, -1),
        _ => (-1, -1),
    };

    /// <summary>The real symmetric spectral projector P_λ of Theorem 11(b).</summary>
    public Matrix<double> Projector(DftEigenvalue lambda) => _projectors[lambda];

    /// <summary>Multiplicities as the traces of the real projectors (Theorem 11(b)).</summary>
    public DftEigenvalueMultiplicities Multiplicities
    {
        get
        {
            int T(DftEigenvalue l) => (int)Math.Round(Projector(l).Trace());
            return new DftEigenvalueMultiplicities(
                T(DftEigenvalue.One), T(DftEigenvalue.MinusOne), T(DftEigenvalue.MinusJ), T(DftEigenvalue.J));
        }
    }

    /// <summary>Multiplicity m_λ.</summary>
    public int Multiplicity(DftEigenvalue lambda) => (int)Math.Round(Projector(lambda).Trace());

    /// <summary>
    /// A real orthonormal basis (as columns) of the range of P_λ, i.e. real DFT eigenvectors for λ. Only needed for
    /// the explicit product form of the rotor; the blades themselves are basis-free.
    /// </summary>
    public Matrix<double> RealEigenbasis(DftEigenvalue lambda)
    {
        var p = Projector(lambda);
        var evd = p.Evd(Symmetricity.Symmetric);
        var columns = Enumerable.Range(0, Size).Where(i => evd.EigenValues[i].Real > 0.5)
            .Select(i => evd.EigenVectors.Column(i)).ToArray();
        return columns.Length == 0
            ? Matrix<double>.Build.Dense(Size, 0)
            : Matrix<double>.Build.DenseOfColumnVectors(columns);
    }

    /// <summary>
    /// The Cartan eigenblade B_λ = Σ (P_λ)_kl e_k ∧ ē_l as a 2N×2N skew matrix [[0, −P_λ], [P_λ, 0]]: the sum of
    /// m_λ orthogonal J-invariant planes vᵢ ∧ Jvᵢ (Theorem 11(c)).
    /// </summary>
    public Matrix<double> Eigenblade(DftEigenvalue lambda) => RealifySymmetric(Projector(lambda));

    /// <summary>B_N = [[0, −K], [K, 0]] = π B₋₁ + (π/2)(Bⱼ − B₋ⱼ), with exp(B_N) = Q_N (Theorem 11(c)).</summary>
    public Matrix<double> Generator => RealifySymmetric(Logarithm);

    /// <summary>
    /// The eigenvector-free fractional DFT Fᵗ = Σ e^{jtθ_λ} P_λ (Theorem 11(e)). F⁰ = I, F¹ = F; t ↦ Fᵗ is a
    /// one-parameter group.
    /// </summary>
    public Matrix<Complex> FractionalPower(double t, bool alternativeBranch = false)
    {
        var result = Matrix<Complex>.Build.Dense(Size, Size);
        foreach (var lambda in AllEigenvalues)
            result += Complex.FromPolarCoordinates(1, t * Angle(lambda, alternativeBranch)) *
                      Projector(lambda).ToComplex();
        return result;
    }

    /// <summary>
    /// The realified fractional path R(t) = exp(t B_N) = realify(Fᵗ) = [[cos tK, −sin tK], [sin tK, cos tK]],
    /// computed in closed form from the projectors.
    /// </summary>
    public Matrix<double> RealFractionalPath(double t, bool alternativeBranch = false) =>
        LinearAlgebraKernels.Realify(FractionalPower(t, alternativeBranch));

    /// <summary>Corollary 11.1: dim of the real commutant of Q_N = (2m₁)² + (2m₋₁)² + 2(mⱼ + m₋ⱼ)².</summary>
    public int PredictedCommutantDimension
    {
        get
        {
            var m = Multiplicities;
            return 4 * m.One * m.One + 4 * m.MinusOne * m.MinusOne + 2 * (m.J + m.MinusJ) * (m.J + m.MinusJ);
        }
    }

    /// <summary>Corollary 11.2: S_N⁴ = (−1)^{mⱼ + m₋ⱼ}.</summary>
    public int SpinLiftFourthPowerSign
    {
        get
        {
            var m = Multiplicities;
            return (m.J + m.MinusJ) % 2 == 0 ? 1 : -1;
        }
    }

    /// <summary>Corollary 11.2: 8 when N ≡ 0 or 3 (mod 4), 4 when N ≡ 1 or 2 (mod 4).</summary>
    public int SpinLiftPeriod => SpinLiftFourthPowerSign == 1 ? 4 : 8;

    /// <summary>Corollary 11.2: the scalar part Π cos(θᵢ/2), which is 0 because m₋₁ ≥ 1.</summary>
    public double SpinLiftScalarPart
    {
        get
        {
            var product = 1.0;
            foreach (var lambda in AllEigenvalues)
                product *= Math.Pow(Math.Cos(Angle(lambda) / 2), Multiplicity(lambda));
            return product;
        }
    }

    /// <summary>Corollary 11.2 in closed form from N alone.</summary>
    public static int PredictedSpinLiftPeriod(int n) => (n % 4 == 0 || n % 4 == 3) ? 8 : 4;

    /// <summary>[[0, −S], [S, 0]] for a real symmetric S: the realification of jS.</summary>
    private static Matrix<double> RealifySymmetric(Matrix<double> s)
    {
        var n = s.RowCount;
        var m = Matrix<double>.Build.Dense(2 * n, 2 * n);
        m.SetSubMatrix(0, n, -s);
        m.SetSubMatrix(n, 0, s);
        return m;
    }
}
