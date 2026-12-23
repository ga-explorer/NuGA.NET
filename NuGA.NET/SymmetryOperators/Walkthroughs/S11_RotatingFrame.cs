using Complex = System.Numerics.Complex;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §11 — Theorem 5 (rotating-frame symmetry and mirror coupling).
///
/// Swap the symmetry: instead of plain time shifts, ask for invariance under "twisted" shifts
/// (T_s z)(t) = e^{jω₀s} z(t − s) — a time shift seen from a frame rotating at ω₀ (the dq frame of a machine).
/// The class grows: it now contains widely linear operators y = a ∗ z + b ∗ conj z in the rotating frame. In the
/// stationary frame each input frequency ω couples only to itself and to its mirror 2ω₀ − ω. This is where the
/// conjugate part A₋ of Montoya–Eid lives (Theorem 4 showed it cannot live in a time-invariant operator).
///
/// Library types used: <see cref="RotatingFrameOperator"/> (FromDqGains, Apply, ToRealMatrix, TwistedShift,
/// MirrorBin, FrequencyResponse, PairRho), <see cref="SymmetryGroups.TwistedTimeShift"/>,
/// <see cref="ComplexStructureSplit.RhoJ"/> and <see cref="UnitaryDft"/>.
/// </summary>
public static class S11_RotatingFrame
{
    public static void Run()
    {
        Fmt.Chapter("11", "Rotating-frame symmetry couples each frequency to its mirror (Theorem 5)");

        const int t = 48, baseBin = 6;
        // A salient machine-like model: d-axis gain 1.0, q-axis gain 0.6 (the example of [4]).
        var op = RotatingFrameOperator.FromDqGains(t, baseBin, dGain: 1.0, qGain: 0.6);
        Fmt.Line($"T = {t}, w0 at bin {baseBin};  a = {Fmt.F(op.A[0].Real, 2)} (complex-linear),  b = {Fmt.F(op.B[0].Real, 2)} (conjugate-linear)");

        Fmt.Section("Which shifts does it commute with?");
        var l = op.ToRealMatrix();                                           // the operator on (Re z, Im z) in R^96
        double twisted = 0;
        for (var s = 0; s < t; s++)
            twisted = Math.Max(twisted, LinearAlgebraKernels.Commutator(l, op.TwistedShift(s)).FrobeniusNorm() / l.FrobeniusNorm());
        var plain = LinearAlgebraKernels.Commutator(l, SymmetryGroups.PlainShiftOnComplexSignal(t, 1)).FrobeniusNorm() / l.FrobeniusNorm();
        Fmt.Check("max_s ||[L, T_s^w0]|| / ||L||   (twisted shifts)", twisted);
        Fmt.Check("rho_G(L) for G = SymmetryGroups.TwistedTimeShift(48, 6)", EquivariantProjection.Rho(l, SymmetryGroups.TwistedTimeShift(t, baseBin)));
        Fmt.Value("||[L, T_1]|| / ||L||   (plain shift)          <- not time-invariant", Fmt.F(plain, 2));

        Fmt.Section("Mirror coupling: feed a pure tone at bin 9");
        const int inBin = 9;
        var tone = Enumerable.Range(0, t).Select(k => Complex.FromPolarCoordinates(1, 2 * Math.PI * inBin * k / t)).ToArray();
        var spectrum = UnitaryDft.Forward(op.Apply(tone));
        for (var m = 0; m < t; m++)
        {
            var gain = spectrum[m].Magnitude / Math.Sqrt(t);               // the unit tone has |X(9)| = sqrt(T)
            if (gain > 1e-9) Fmt.Line($"output bin {m,2}: gain {Fmt.F(gain, 4)}");
        }
        var (direct, mirror) = op.FrequencyResponse(inBin);
        Fmt.Line($"FrequencyResponse(9): direct {Fmt.C(direct)}, mirror {Fmt.C(mirror)};  MirrorBin(9) = 2*6 - 9 = {op.MirrorBin(inBin)}");

        Fmt.Section("How 'non-complex' is it? rho_J for the mirror pair (Theorem 2 with G = <J>)");
        var rhoJ = ComplexStructureSplit.RhoJ(l, PhasorVector.J(t));        // J = multiplication by j on (Re z, Im z)
        Fmt.Line($"rho_J of the whole operator = {Fmt.F(rhoJ, 6)}     PairRho(9) = {Fmt.F(op.PairRho(inBin), 6)}     (paper: 0.242536)");
    }
}
