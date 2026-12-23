using MathNet.Numerics.LinearAlgebra;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.SymmetryOperators.Polarization;

/// <summary>
/// One circular component c·e_± of a Fourier coefficient: a bivector exponential in the sense of Dalal [2].
/// <para>
/// With an oriented orthonormal plane basis (p, q) and e_± = (p ± jq)/√2 (Theorem 6), the time-domain trajectory
/// is Re(c e_± e^{jθ}), a circle of radius |c|/√2 in the plane P = span{p, q}. Expanding,
/// Re(c e₊ e^{jθ}) = (|c|/√2)(p cos φ − q sin φ) and Re(c e₋ e^{jθ}) = (|c|/√2)(p cos φ + q sin φ), φ = θ + arg c:
/// the e₋ component turns from p toward q (sense +1), the e₊ component from p toward −q (sense −1).
/// </para>
/// <para>
/// In geometric-algebra language the plane is the unit bivector p ∧ q and the motion is a rotor exponential
/// exp(∓(p∧q)θ) applied to a vector of length |c|/√2.
/// </para>
/// </summary>
/// <param name="Coefficient">c (α for e₊, β for e₋).</param>
/// <param name="IsPlus">True for the e₊ component, false for e₋.</param>
/// <param name="P">First vector of the oriented plane basis.</param>
/// <param name="Q">Second vector of the oriented plane basis.</param>
public sealed record CircularComponent(Complex Coefficient, bool IsPlus, Vector<double> P, Vector<double> Q)
{
    /// <summary>The isotropic unit vector e_± = (p ± jq)/√2.</summary>
    public Vector<Complex> Basis
    {
        get
        {
            var sign = IsPlus ? 1.0 : -1.0;
            return Vector<Complex>.Build.Dense(P.Count, i => new Complex(P[i], sign * Q[i]) / Math.Sqrt(2));
        }
    }

    /// <summary>The complex vector c·e_± whose trajectory Re(c e_± e^{jθ}) is the circle.</summary>
    public Vector<Complex> Phasor => Coefficient * Basis;

    /// <summary>The radius |c|/√2 (Theorem 6(b)).</summary>
    public double Radius => Coefficient.Magnitude / Math.Sqrt(2);

    /// <summary>Rotation sense in the oriented plane (p, q): +1 for e₋ (p → q), −1 for e₊ (p → −q).</summary>
    public int Sense => IsPlus ? -1 : 1;

    /// <summary>The point Re(c e_± e^{jθ}) of the trajectory.</summary>
    public Vector<double> Evaluate(double theta)
    {
        var e = Complex.FromPolarCoordinates(1, theta);
        return Vector<double>.Build.Dense(P.Count, i => (Phasor[i] * e).Real);
    }
}

/// <summary>The result of Theorem 6 for one Fourier coefficient z.</summary>
/// <param name="Plus">α e₊.</param>
/// <param name="Minus">β e₋.</param>
/// <param name="IsLinear">True if Re z and Im z are parallel (linear polarization: the plane is not unique).</param>
/// <param name="OutOfPlaneResidual">‖z − αe₊ − βe₋‖ — zero when z lies in the plane (always for the adaptive plane).</param>
public sealed record PolarizationResult(CircularComponent Plus, CircularComponent Minus, bool IsLinear, double OutOfPlaneResidual)
{
    /// <summary>Semi-major axis of the ellipse Re(z e^{jθ}): (|α| + |β|)/√2 (Theorem 6(c)).</summary>
    public double SemiMajor => (Plus.Coefficient.Magnitude + Minus.Coefficient.Magnitude) / Math.Sqrt(2);

    /// <summary>Semi-minor axis: ||α| − |β||/√2 (Theorem 6(c)).</summary>
    public double SemiMinor => Math.Abs(Plus.Coefficient.Magnitude - Minus.Coefficient.Magnitude) / Math.Sqrt(2);

    /// <summary>αe₊ + βe₋ (equals z by Theorem 6(a)).</summary>
    public Vector<Complex> Reconstruct() => Plus.Phasor + Minus.Phasor;

    /// <summary>|α|² + |β|² (equals ‖z‖² by Theorem 6(a), Parseval).</summary>
    public double Energy => Math.Pow(Plus.Coefficient.Magnitude, 2) + Math.Pow(Minus.Coefficient.Magnitude, 2);
}

/// <summary>
/// Theorem 6 (polarization decomposition), §12 — the answer to the decomposition problem left open by Dalal [2].
/// <para>
/// Let z = a + jb ∈ ℂᴺ (a, b ∈ ℝᴺ linearly independent) be the Fourier coefficient of a real vector signal at ω &gt; 0,
/// so that the signal component Re(z e^{jωt}) is an ellipse in the polarization plane P = span{a, b}. With (p, q) an
/// oriented orthonormal basis of P and e_± = (p ± jq)/√2:
/// (a) z = αe₊ + βe₋ uniquely, α = ⟨e₊, z⟩, β = ⟨e₋, z⟩, and ‖z‖² = |α|² + |β|²;
/// (b) Re(αe₊e^{jωt}) and Re(βe₋e^{jωt}) are circles in P of radii |α|/√2, |β|/√2 rotating in opposite senses;
/// (c) the ellipse has semi-axes (|α| + |β|)/√2 and ||α| − |β||/√2;
/// (d) Re(w e^{jωt}) is a circle iff w·w = 0 (<see cref="Isotropy"/>).
/// If a ∥ b (linear polarization) the plane is not unique, |α| = |β|, and any plane containing a works.
/// </para>
/// <para>
/// <b>Corollary 6.1.</b> For a zero-sum three-phase phasor the polarization plane is the Clarke plane ⟂ (1,1,1),
/// the isotropic vectors are the normalized positive/negative-sequence sets, and Theorem 6 <i>is</i> Fortescue's
/// positive/negative split. <see cref="InPlane"/> performs the split in a prescribed plane.
/// </para>
/// <para>
/// <b>Proposition 10.2.</b> <see cref="Decompose"/> uses the signal's own plane, so it is exact and unique but not
/// additive in z; <see cref="InPlane"/> with a plane fixed by symmetry is linear.
/// </para>
/// </summary>
public static class PolarizationDecomposition
{
    /// <summary>
    /// Decompose z in its own polarization plane. Orientation convention: p = a/‖a‖ and q is the unit component of b
    /// orthogonal to a (so the plane is oriented by a ∧ b); if a ≈ 0 the roles of a and b are swapped (p = b/‖b‖).
    /// </summary>
    public static PolarizationResult Decompose(Vector<Complex> z, double tolerance = 1e-12)
    {
        var n = z.Count;
        if (n < 2) throw new ArgumentException("Polarization needs at least two channels.");

        var a = Vector<double>.Build.Dense(n, i => z[i].Real);
        var b = Vector<double>.Build.Dense(n, i => z[i].Imaginary);
        var scale = Math.Max(a.L2Norm(), b.L2Norm());

        if (scale == 0)
        {
            var e0 = Vector<double>.Build.Dense(n);
            e0[0] = 1;
            var e1 = Vector<double>.Build.Dense(n);
            e1[1] = 1;
            return InPlane(z, e0, e1) with { IsLinear = true };
        }

        // Choose the leading vector (the larger of a, b, so p is well conditioned) and orthogonalize the other.
        var (lead, other) = a.L2Norm() >= tolerance * scale ? (a, b) : (b, a);
        var p = lead / lead.L2Norm();
        var r = other - p.DotProduct(other) * p;

        bool isLinear;
        Vector<double> q;
        if (r.L2Norm() > tolerance * scale)
        {
            q = r / r.L2Norm();
            // A second projection keeps q orthogonal to p to rounding error when r is small.
            q -= p.DotProduct(q) * p;
            q /= q.L2Norm();
            isLinear = false;
        }
        else
        {
            q = AnyOrthogonalUnit(p);
            isLinear = true;
        }

        return InPlane(z, p, q) with { IsLinear = isLinear };
    }

    /// <summary>
    /// Decompose z against a prescribed oriented orthonormal plane (p, q): α = ⟨e₊, z⟩, β = ⟨e₋, z⟩. If z is not in
    /// the complex span of the plane, the out-of-plane residual is reported.
    /// </summary>
    public static PolarizationResult InPlane(Vector<Complex> z, Vector<double> p, Vector<double> q)
    {
        var plus = new CircularComponent(Complex.Zero, true, p, q);
        var minus = new CircularComponent(Complex.Zero, false, p, q);
        var alpha = LinearAlgebraKernels.HermitianInner(plus.Basis, z);
        var beta = LinearAlgebraKernels.HermitianInner(minus.Basis, z);

        plus = plus with { Coefficient = alpha };
        minus = minus with { Coefficient = beta };
        var residual = (z - plus.Phasor - minus.Phasor).L2Norm();

        var a = Vector<double>.Build.Dense(z.Count, i => z[i].Real);
        var b = Vector<double>.Build.Dense(z.Count, i => z[i].Imaginary);
        var cross = Math.Sqrt(Math.Max(0, a.DotProduct(a) * b.DotProduct(b) - Math.Pow(a.DotProduct(b), 2)));

        return new PolarizationResult(plus, minus, cross <= 1e-12 * Math.Max(1, a.DotProduct(a) + b.DotProduct(b)), residual);
    }

    private static Vector<double> AnyOrthogonalUnit(Vector<double> p)
    {
        // Gram–Schmidt on the standard basis vector least aligned with p.
        var index = 0;
        for (var i = 1; i < p.Count; i++)
            if (Math.Abs(p[i]) < Math.Abs(p[index])) index = i;

        var e = Vector<double>.Build.Dense(p.Count);
        e[index] = 1;
        var r = e - p.DotProduct(e) * p;
        return r / r.L2Norm();
    }
}
