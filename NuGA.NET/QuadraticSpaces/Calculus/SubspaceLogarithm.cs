using NuGA.NET.Matrices;
using NuGA.NET.Matrices.MatrixFunctions;
using static NuGA.NET.QuadraticSpaces.Calculus.CalculusMatrices;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// The geodesic between two subspaces with orthonormal bases Q and Q₂: the matrix H with QᵀH = 0 for which the rotation by
/// W = H·Qᵀ − Q·Hᵀ takes the span of Q to the span of Q₂. The subspaces have 1 to n − 1 dimensions.
/// </summary>
internal sealed class SubspaceLogarithm
{
    public const double RightAngle = 1e-10;

    private readonly RealMatrix _q, _q2;
    private readonly Lazy<(RealMatrix U, double[] S, RealMatrix Vt)> _svd;
    private readonly Lazy<(RealMatrix Back, RealMatrix Turn)> _turn;

    public SubspaceLogarithm(RealMatrix q, RealMatrix q2)
    {
        (_q, _q2) = (q, q2);
        var svd = q.TransposeThisAndMultiply(q2).SafeSvd();
        var k = q.ColumnCount;
        if (svd.S[k - 1] <= RightAngle)
            throw new ArgumentException("A principal angle is a right angle, so the shortest geodesic is not unique.");

        Matrix = Zeros(q.RowCount, k);
        for (var j = 0; j < k; j++)
            Matrix += Across(q, q2, svd.U.Column(j), svd.VT.Row(j), svd.S[j]).OuterProduct(svd.U.Column(j));
        IsSameOrientation = svd.U.Determinant() * svd.VT.Determinant() > 0;
        var half = Matrix.TransposeAndMultiply(q);
        Generator = half - half.Transpose();
        _svd = new(() =>
        {
            var h = Matrix.SafeSvd();

            return (h.U, h.S.ToArray(), h.VT);
        });
        _turn = new(() =>
        {
            var back = (-Generator).ExpViaPade().Result;

            return (back, q2.TransposeThisAndMultiply(Generator.ExpViaPade().Result * q));
        });
    }

    /// <summary>The matrix H.</summary>
    public RealMatrix Matrix { get; }

    /// <summary>The matrix W.</summary>
    public RealMatrix Generator { get; }

    /// <summary>True if the rotation takes the orientation of Q to that of Q₂.</summary>
    public bool IsSameOrientation { get; }

    /// <summary>θ times the unit vector from the principal vector Q·u toward Q₂·v, for the principal angle θ.</summary>
    public static RealVector Across(RealMatrix q, RealMatrix q2, RealVector u, RealVector v, double cosine)
    {
        var across = q2 * v - q * u * cosine;
        var sine = across.L2Norm();

        return sine > 0 ? across * (Math.Atan2(sine, cosine) / sine) : across;
    }

    public static double InverseSinc(double x) => x == 0 ? 1 : x / Math.Sin(x);

    public static double XCotX(double x) => x == 0 ? 1 : x / Math.Tan(x);

    /// <summary>The function f of the root of the curvature operator of the geodesic, for a matrix X with QᵀX = 0.</summary>
    /// <remarks>
    /// In the singular vectors of H the operator acts on the symmetric and antisymmetric parts of X. Its eigenvalues are the
    /// differences and the sums of the principal angles.
    /// </remarks>
    public RealMatrix Jacobi(RealMatrix x, Func<double, double> f)
    {
        var (u, s, vt) = _svd.Value;
        var y = u.TransposeThisAndMultiply(x).TransposeAndMultiply(vt);
        var k = s.Length;
        for (var j = 0; j < k; j++)
        {
            for (var i = 0; i <= j; i++)
            {
                var even = 0.5 * (y[i, j] + y[j, i]) * f(s[i] - s[j]);
                var odd = 0.5 * (y[i, j] - y[j, i]) * f(s[i] + s[j]);
                (y[i, j], y[j, i]) = (even + odd, even - odd);
            }

            for (var i = k; i < y.RowCount; i++) y[i, j] *= f(s[j]);
        }

        return u * y * vt;
    }

    /// <summary>A rate of Q₂, turned back along the geodesic to Q.</summary>
    public RealMatrix PullBack(RealMatrix n2)
    {
        var x = _turn.Value.Back * n2 * _turn.Value.Turn;

        return x - _q * _q.TransposeThisAndMultiply(x);
    }

    /// <summary>The rate of W when the bases have the rates N₁ and N₂.</summary>
    public RealMatrix GeneratorRate(RealMatrix n1, RealMatrix n2)
    {
        // The velocity that moves Q with the rate N₁. The logarithm turns with it.
        var turn = n1.TransposeAndMultiply(_q);
        turn -= turn.Transpose();
        var rest = n2 - turn * _q2;
        var dh = Jacobi(PullBack(rest - _q2 * _q2.TransposeThisAndMultiply(rest)), InverseSinc);
        var half = dh.TransposeAndMultiply(_q) + turn * Generator;

        return half - half.Transpose();
    }
}
