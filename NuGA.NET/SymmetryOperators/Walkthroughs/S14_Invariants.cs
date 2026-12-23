using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §14 — Theorem 9 (invariants of the class), together with Proposition 3.1 (the correct way to filter
/// in the sequence domain), which is where the draft went wrong.
///
/// Parseval (9a) and real-signal pairing (9b) are checked in §9, and order four (9e) in §13. This chapter covers
/// balanced circuits at one frequency: how to apply them in the sequence domain (Prop. 3.1), the self-conjugate
/// sectors (9c) and reciprocity (9d).
///
/// Library types used: <see cref="CirculantOperator"/> (Apply, ApplyViaSequences, ApplyViaBalancedSets, DraftRoute,
/// IsReciprocal, ReciprocityGap, Random), <see cref="SequenceTransform"/> (BalancedSet, Label) and
/// <see cref="SpectralInvariants.IsSelfConjugateSequence"/>.
/// </summary>
public static class S14_Invariants
{
    public static void Run()
    {
        Fmt.Chapter("14", "Balanced circuits in the sequence domain: Prop. 3.1 and the invariants of Theorem 9");

        const int n = 3;
        var rng = new Random(14);

        Fmt.Section("Prop. 3.1: the right and the wrong way to use symmetrical components (200 random circulants)");
        var draft = new List<double>();
        double viaSeq = 0, viaSets = 0;
        for (var trial = 0; trial < 200; trial++)
        {
            var z = CirculantOperator.Random(n, rng);
            var u = Fmt.RandomPhasor(rng, n);
            var zu = z.Apply(u);
            var scale = zu.L2Norm();
            viaSeq = Math.Max(viaSeq, (z.ApplyViaSequences(u) - zu).L2Norm() / scale);
            viaSets = Math.Max(viaSets, (z.ApplyViaBalancedSets(u) - zu).L2Norm() / scale);
            draft.Add((z.DraftRoute(u) - zu).L2Norm() / scale);
        }
        Fmt.Check("ApplyViaSequences     S diag(lambda) S^H u  vs  Zu   (max rel.)", viaSeq);
        Fmt.Check("ApplyViaBalancedSets  sum_k Z(q_k s_k)      vs  Zu   (max rel.)", viaSets);
        Fmt.Value("DraftRoute  S^H sum_k Z(u_k s_k) vs Zu   (median / max relative error)", $"{Fmt.F(Fmt.Median(draft), 2)} / {Fmt.F(draft.Max(), 2)}");
        Fmt.Line("=> the sequence phasors q = S^H u must weight the balanced sets, not the phase phasors u.");

        Fmt.Section("(c) self-conjugate sectors: the zero and alternating sequences are real");
        foreach (var nn in new[] { 3, 4 })
        {
            var seq = new SequenceTransform(nn);
            for (var k = 0; k < nn; k++)
            {
                var imag = Math.Sqrt(seq.BalancedSet(k).Sum(c => c.Imaginary * c.Imaginary));
                var self = SpectralInvariants.IsSelfConjugateSequence(nn, k);
                Fmt.Line($"n = {nn}, k = {k}: {SequenceTransform.Label(nn, k),-11} ||Im s_k|| = {Fmt.F(imag, 3)}   conj(s_k) = s_{(nn - k) % nn}"
                         + (self ? "   <- self-conjugate: J is undefined here" : ""));
            }
        }

        Fmt.Section("(d) reciprocity: Z = Z^T  =>  lambda_k = lambda_{n-k}");
        foreach (var (name, z) in new[] { ("reciprocal", CirculantOperator.Random(n, rng, reciprocal: true)), ("non-reciprocal", CirculantOperator.Random(n, rng)) })
        {
            var l = z.Eigenvalues;
            Fmt.Line($"{name,-15} IsReciprocal = {z.IsReciprocal(),-5}  lambda = {Fmt.C(l[0], 3)} | {Fmt.C(l[1], 3)} | {Fmt.C(l[2], 3)}   ReciprocityGap = {Fmt.E(z.ReciprocityGap())}");
        }
        Fmt.Line("=> equal positive and negative sequence impedances come from reciprocity, not passivity;");
        Fmt.Line("   a rotating machine is balanced but non-reciprocal.");
    }
}
