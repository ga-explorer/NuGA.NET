using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Polarization;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §12 — Theorem 6 (polarization decomposition) and Corollary 6.1 (Fortescue is its Clarke-plane case).
///
/// The question Dalal left open: how do you split a general vector signal into "bivector exponentials" (circular
/// motions in planes)? Answer: Fourier-transform each channel, then split each coefficient z ∈ ℂᴺ into two
/// counter-rotating circles in its own polarization plane.
///
/// Library types used: <see cref="PolarizationDecomposition"/> (Decompose, InPlane), <see cref="PolarizationResult"/>,
/// <see cref="CircularComponent"/>, <see cref="Isotropy"/>, <see cref="ClarkeTransform"/> and
/// <see cref="SequenceTransform"/>.
/// </summary>
public static class S12_Polarization
{
    public static void Run()
    {
        Fmt.Chapter("12", "Any vector phasor = two counter-rotating circles (Theorem 6, Corollary 6.1)");

        Fmt.Section("One worked example in R^3");
        var z = Fmt.RandomPhasor(new Random(12), 3);
        var r = PolarizationDecomposition.Decompose(z);
        Fmt.Line($"z      = {Fmt.V(z)}");
        Fmt.Line($"plane  p = {Fmt.V(r.Plus.P)},  q = {Fmt.V(r.Plus.Q)}");
        Fmt.Line($"alpha  = {Fmt.C(r.Plus.Coefficient)}   -> circle of radius {Fmt.F(r.Plus.Radius)}, sense {r.Plus.Sense:+0;-0}");
        Fmt.Line($"beta   = {Fmt.C(r.Minus.Coefficient)}   -> circle of radius {Fmt.F(r.Minus.Radius)}, sense {r.Minus.Sense:+0;-0}");
        var (major, minor) = ExactSemiAxes(z);
        Fmt.Line($"ellipse semi-axes: (|alpha| +- |beta|)/sqrt2 = {Fmt.F(r.SemiMajor)}, {Fmt.F(r.SemiMinor)};   exact (SVD of [Re z, Im z]) = {Fmt.F(major)}, {Fmt.F(minor)}");

        Fmt.Section("All claims of Theorem 6, 100 random coefficients for each N");
        foreach (var n in new[] { 3, 5, 8 })
        {
            var rng = new Random(100 + n);
            double recon = 0, pars = 0, circle = 0, axes = 0, iso = 0;
            for (var trial = 0; trial < 100; trial++)
            {
                var w = Fmt.RandomPhasor(rng, n);
                var d = PolarizationDecomposition.Decompose(w);
                recon = Math.Max(recon, (d.Reconstruct() - w).L2Norm());                                // (a)
                pars = Math.Max(pars, Math.Abs(w.L2Norm() * w.L2Norm() - d.Energy));                   // (a) Parseval
                circle = Math.Max(circle, Math.Max(Isotropy.RadiusSpread(d.Plus.Phasor), Isotropy.RadiusSpread(d.Minus.Phasor))); // (b)
                var (ma, mi) = ExactSemiAxes(w);
                axes = Math.Max(axes, Math.Max(Math.Abs(ma - d.SemiMajor), Math.Abs(mi - d.SemiMinor))); // (c)
                iso = Math.Max(iso, Math.Max(Isotropy.BilinearSquare(d.Plus.Basis).Magnitude,
                                             Isotropy.BilinearSquare(d.Minus.Basis).Magnitude));       // (d)
            }
            Fmt.Line($"N = {n}:");
            Fmt.Check("  (a) max ||alpha e+ + beta e- - z||", recon);
            Fmt.Check("  (a) max | ||z||^2 - |alpha|^2 - |beta|^2 |", pars);
            Fmt.Check("  (b) max radius spread of each component (Isotropy.RadiusSpread)", circle);
            Fmt.Check("  (c) max semi-axis error vs exact singular values", axes);
            Fmt.Check("  (d) max |e+.e+|, |e-.e-|  (Isotropy.BilinearSquare)", iso);
        }

        Fmt.Section("Corollary 6.1: for a zero-sum 3-phase phasor, polarization = Fortescue");
        var clarke = new ClarkeTransform(3).Matrix;
        var pc = clarke.Row(1);                                    // (2, −1, −1)/√6
        var qc = clarke.Row(2);                                    // (0, 1, −1)/√2
        var seq = new SequenceTransform(3);
        var planeOnly = PolarizationDecomposition.InPlane(Vector<Complex>.Build.Dense(3), pc, qc);
        Fmt.Check("|| e+ (Clarke plane) - s_1 ||", (planeOnly.Plus.Basis - seq.BalancedSet(1)).L2Norm());
        Fmt.Check("|| e- (Clarke plane) - s_2 ||", (planeOnly.Minus.Basis - seq.BalancedSet(2)).L2Norm());

        var rng3 = new Random(61);
        var ones = Vector<double>.Build.Dense(3, 1.0);
        double planeErr = 0, fixedErr = 0, adaptiveErr = 0;
        for (var trial = 0; trial < 100; trial++)
        {
            var v = Fmt.RandomPhasor(rng3, 3);
            var u = v - v.Sum() / 3;                                 // zero sum: no zero sequence
            var fortescuePlus = seq.Component(u, 1);
            var fortescueMinus = seq.Component(u, 2);

            // Symmetry-fixed: decompose in the Clarke plane.
            var f = PolarizationDecomposition.InPlane(u, pc, qc);
            fixedErr = Math.Max(fixedErr, (f.Plus.Phasor - fortescuePlus).L2Norm() + (f.Minus.Phasor - fortescueMinus).L2Norm());

            // Signal-adaptive: the plane found from u itself IS the Clarke plane (orthogonal to (1, 1, 1)) …
            var a = PolarizationDecomposition.Decompose(u);
            Vector<double> p = a.Plus.P, q = a.Plus.Q;
            planeErr = Math.Max(planeErr, Math.Abs(p.DotProduct(ones)) + Math.Abs(q.DotProduct(ones)));
            // … and once it is oriented like the Clarke basis (normal p × q along +(1, 1, 1)) the split is identical.
            var normal = (p[1] * q[2] - p[2] * q[1]) + (p[2] * q[0] - p[0] * q[2]) + (p[0] * q[1] - p[1] * q[0]);
            if (normal < 0) a = PolarizationDecomposition.InPlane(u, p, -q);
            adaptiveErr = Math.Max(adaptiveErr, (a.Plus.Phasor - fortescuePlus).L2Norm() + (a.Minus.Phasor - fortescueMinus).L2Norm());
        }
        Fmt.Check("polarization plane is orthogonal to (1,1,1):  max |p.1| + |q.1|", planeErr);
        Fmt.Check("Clarke-plane split vs Fortescue components (100 phasors)", fixedErr);
        Fmt.Check("signal's own plane (oriented) vs Fortescue components", adaptiveErr);
        Fmt.Line($"Labels (§3.2, SequenceTransform.Label): s_1 is {SequenceTransform.Label(3, 1)}, s_2 is {SequenceTransform.Label(3, 2)} sequence in abc order.");
    }

    /// <summary>The exact semi-axes of t ↦ Re(z e^{jθ}) = a cos θ − b sin θ: the singular values of [a, b].</summary>
    private static (double Major, double Minor) ExactSemiAxes(Vector<Complex> z)
    {
        var m = Matrix<double>.Build.Dense(z.Count, 2, (i, j) => j == 0 ? z[i].Real : z[i].Imaginary);
        var sv = m.Svd(computeVectors: false).S;
        return (sv[0], sv[1]);
    }
}
