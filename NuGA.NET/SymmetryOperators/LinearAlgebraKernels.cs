using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;

namespace NuGA.NET.SymmetryOperators;

/// <summary>
/// Small, explicit linear-algebra kernels shared by every layer of the library.
/// <para>
/// The operator theory of the paper ("Symmetry-Indexed Operator Theory for Vector-Valued Signals", v4, Part III)
/// is stated for bounded real-linear operators on a finite-dimensional real space. In this library every such
/// operator is a dense <see cref="Matrix{T}"/> of doubles, and every statement of the paper about operators
/// ("commutes with", "orthogonal projection in the Frobenius inner product", "null space of the commutation
/// constraints") reduces to one of the kernels below. They are written for clarity, not speed: the matrices
/// that occur in the theory are small (at most a few hundred rows).
/// </para>
/// </summary>
public static class LinearAlgebraKernels
{
    /// <summary>Default absolute tolerance used for "is zero" decisions on quantities of order one.</summary>
    public const double DefaultTolerance = 1e-9;

    /// <summary>
    /// The Frobenius (Hilbert–Schmidt) inner product ⟨A, B⟩ = tr(AᵀB) = Σᵢⱼ AᵢⱼBᵢⱼ.
    /// Theorem 2 (§8) states that the group average is the orthogonal projection onto the operator class in
    /// exactly this inner product.
    /// </summary>
    public static double FrobeniusInner(Matrix<double> a, Matrix<double> b)
    {
        if (a.RowCount != b.RowCount || a.ColumnCount != b.ColumnCount)
            throw new ArgumentException("Matrices must have the same shape.");

        var sum = 0d;
        for (var j = 0; j < a.ColumnCount; j++)
        for (var i = 0; i < a.RowCount; i++)
            sum += a[i, j] * b[i, j];

        return sum;
    }

    /// <summary>The Frobenius norm ‖A‖ = √⟨A, A⟩ used by the index ρ_G of Theorem 2.</summary>
    public static double FrobeniusNorm(Matrix<double> a) => a.FrobeniusNorm();

    /// <summary>The Frobenius norm of a complex matrix, ‖A‖ = √(Σ|Aᵢⱼ|²).</summary>
    public static double FrobeniusNorm(Matrix<Complex> a) => a.FrobeniusNorm();

    /// <summary>
    /// The commutator [A, X] = AX − XA. An operator A belongs to the class 𝒜(G) of the Axiom (§6) exactly when
    /// [A, g] = 0 for every g in G (equivalently, for every generator of G, or every Lie-algebra generator of a
    /// connected G).
    /// </summary>
    public static Matrix<double> Commutator(Matrix<double> a, Matrix<double> x) => a * x - x * a;

    /// <summary>The complex commutator [A, X] = AX − XA.</summary>
    public static Matrix<Complex> Commutator(Matrix<Complex> a, Matrix<Complex> x) => a * x - x * a;

    /// <summary>
    /// Column-major vectorization vec(A), the coordinate in which "A commutes with X" becomes the linear system
    /// (Xᵀ ⊗ I − I ⊗ X) vec(A) = 0 (because vec(AX) = (Xᵀ ⊗ I) vec(A) and vec(XA) = (I ⊗ X) vec(A)).
    /// </summary>
    public static Vector<double> Vectorize(Matrix<double> a) =>
        Vector<double>.Build.DenseOfArray(a.ToColumnMajorArray());

    /// <summary>Inverse of <see cref="Vectorize"/>: reshape a vector of length d² into a d × d matrix.</summary>
    public static Matrix<double> Unvectorize(Vector<double> v, int dimension)
    {
        if (v.Count != dimension * dimension)
            throw new ArgumentException("Vector length must equal dimension².");

        return Matrix<double>.Build.Dense(dimension, dimension, v.ToArray());
    }

    /// <summary>
    /// The constraint matrix C_X = Xᵀ ⊗ I − I ⊗ X whose null space is the set of vec(A) with AX = XA.
    /// </summary>
    public static Matrix<double> CommutationConstraint(Matrix<double> x)
    {
        var d = x.RowCount;
        var identity = Matrix<double>.Build.DenseIdentity(d);

        return x.Transpose().KroneckerProduct(identity) - identity.KroneckerProduct(x);
    }

    /// <summary>
    /// An orthonormal basis of the null space of the symmetric positive semidefinite matrix M (the eigenvectors
    /// of M whose eigenvalue is at most <paramref name="relativeTolerance"/> × the largest eigenvalue).
    /// <para>
    /// Used by <c>Commutant.Compute</c>: the commutant is the null space of Σ_X C_Xᵀ C_X, which is the numerical
    /// procedure the paper reports for Table 3 ("null space of the commutation constraints").
    /// </para>
    /// </summary>
    public static IReadOnlyList<Vector<double>> NullSpaceOfSymmetricPsd(Matrix<double> m,
        double relativeTolerance = 1e-10)
    {
        var evd = m.Evd(Symmetricity.Symmetric);
        var eigenvalues = evd.EigenValues.Select(z => z.Real).ToArray();
        var scale = Math.Max(1d, eigenvalues.Max(Math.Abs));

        var basis = new List<Vector<double>>();
        for (var i = 0; i < eigenvalues.Length; i++)
        {
            if (Math.Abs(eigenvalues[i]) <= relativeTolerance * scale)
                basis.Add(evd.EigenVectors.Column(i));
        }

        return basis;
    }

    /// <summary>
    /// Realification of a complex matrix M = A + jB acting on ℂⁿ: the real 2n × 2n matrix [[A, −B], [B, A]] acting on
    /// the embedded vectors (Re u; Im u). This is how every complex statement of the paper (phasor space ℂⁿ ≅ ℝ²ⁿ,
    /// §2 and §6) becomes a statement about real-linear operators.
    /// </summary>
    public static Matrix<double> Realify(Matrix<Complex> m)
    {
        var r = m.RowCount;
        var c = m.ColumnCount;
        var result = Matrix<double>.Build.Dense(2 * r, 2 * c);

        for (var i = 0; i < r; i++)
        for (var j = 0; j < c; j++)
        {
            var z = m[i, j];
            result[i, j] = z.Real;
            result[i, j + c] = -z.Imaginary;
            result[i + r, j] = z.Imaginary;
            result[i + r, j + c] = z.Real;
        }

        return result;
    }

    /// <summary>The rank of a complex matrix (number of singular values above a relative tolerance).</summary>
    public static int Rank(Matrix<Complex> m, double relativeTolerance = 1e-10)
    {
        var singularValues = m.Svd(false).S.Select(z => z.Real).ToArray();
        if (singularValues.Length == 0) return 0;

        var scale = Math.Max(1d, singularValues.Max());
        return singularValues.Count(s => s > relativeTolerance * scale);
    }

    /// <summary>The bilinear (not Hermitian) dot product w·w = Σ wᵢ². Theorem 6(d) and Theorem 10 use it.</summary>
    public static Complex BilinearDot(Vector<Complex> a, Vector<Complex> b)
    {
        var sum = Complex.Zero;
        for (var i = 0; i < a.Count; i++) sum += a[i] * b[i];
        return sum;
    }

    /// <summary>The Hermitian inner product ⟨a, b⟩ = Σ conj(aᵢ) bᵢ (conjugate-linear in the first slot).</summary>
    public static Complex HermitianInner(Vector<Complex> a, Vector<Complex> b)
    {
        var sum = Complex.Zero;
        for (var i = 0; i < a.Count; i++) sum += Complex.Conjugate(a[i]) * b[i];
        return sum;
    }

    /// <summary>Positive remainder: i mod n in [0, n).</summary>
    public static int Mod(int i, int n) => ((i % n) + n) % n;
}
