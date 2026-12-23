using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Ladder;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §8 — Theorem 2 (equivariant approximation), plus the §15 ladder.
///
/// Real devices are never exactly symmetric. Theorem 2 says how far an operator A is from the class 𝒜(G) and what
/// the closest symmetric operator is: the group average 𝒫_G(A) = ∫ g A g⁻¹ dg.
///
/// Library types used: <see cref="ISymmetryGroup.Average"/> (every group implements its Haar average),
/// <see cref="EquivariantProjection"/> (Project, Rho, Nested), <see cref="ComplexStructureSplit"/> (A₊, A₋, ρ_J),
/// <see cref="CommutantAnalysis.ProjectOntoBasis"/> and <see cref="OperatorLadder.Classify"/>.
/// </summary>
public static class S08_EquivariantApproximation
{
    public static void Run()
    {
        Fmt.Chapter("8", "Equivariant approximation: group averaging is the best symmetric fit (Theorem 2)");

        const int n = 3;
        var z3 = SymmetryGroups.CyclicPhaseShift(n);                   // G1 = Z3 (balanced, may be widely linear)
        var g = SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(n);     // G2 = Z3 x U(1)_J (balanced circuits)
        Fmt.Line($"G = {g.Name}: Average = (Z3 average) o (U(1)_J average) = {g.First.Name} then {g.Second.Name}");

        var a = Fmt.RandomMatrix(new Random(2026), 2 * n, 2 * n);    // an arbitrary, unbalanced phasor operator
        var pa = EquivariantProjection.Project(a, g);

        Fmt.Section("P_G(A) lands in the class, and is a projection");
        var cls = new OperatorClass(g);
        foreach (var gen in g.Generators)
            Fmt.Check("|| [P_G(A), X] ||  for a generator X", LinearAlgebraKernels.Commutator(pa, gen).FrobeniusNorm());
        Fmt.Line($"OperatorClass.Contains(P_G(A)) = {cls.Contains(pa)},   OperatorClass.Contains(A) = {cls.Contains(a)}");
        Fmt.Check("|| P_G(P_G(A)) - P_G(A) ||   (idempotent)", (EquivariantProjection.Project(pa, g) - pa).FrobeniusNorm());

        Fmt.Section("P_G(A) is the ORTHOGONAL projection: same as least squares onto a commutant basis");
        var basis = CommutantAnalysis.Basis(g);
        Fmt.Line($"orthonormal commutant basis from the null space: {basis.Count} matrices (Table 3: 2n = 6)");
        Fmt.Check("|| P_G(A) - CommutantAnalysis.ProjectOntoBasis(A) ||", (pa - CommutantAnalysis.ProjectOntoBasis(a, basis)).FrobeniusNorm());
        var b = cls.Random(new Random(7));                                // some other member of A(G)
        Fmt.Check("< A - P_G(A), B >  for B in A(G)   (residual is orthogonal)", Math.Abs(LinearAlgebraKernels.FrobeniusInner(a - pa, b)));

        Fmt.Section("The symmetry index rho_G(A) = ||A - P_G(A)|| / ||A||");
        var nearly = pa + 0.05 * a;
        Fmt.Value("rho_G(A)              random A: far from balanced", Fmt.F(EquivariantProjection.Rho(a, g)));
        Fmt.Value("rho_G(P_G A + 0.05 A) a slightly unbalanced device", Fmt.F(EquivariantProjection.Rho(nearly, g)));
        Fmt.Check("rho_G(P_G(A))         already in the class", EquivariantProjection.Rho(pa, g));

        Fmt.Section("Special case G = U(1)_J: rho_J = ||[A, J]|| / (2 ||A||)  (Montoya-Eid, Prop. 6)");
        var j = PhasorVector.J(n);
        var rhoAvg = EquivariantProjection.Rho(a, SymmetryGroups.QuarterTurn(n));
        Fmt.Line($"group average: {Fmt.F(rhoAvg, 6)}    ComplexStructureSplit.RhoJ: {Fmt.F(ComplexStructureSplit.RhoJ(a, j), 6)}");
        Fmt.Check("|| P_U(1)(A) - A_plus ||,  A_plus = (A - JAJ)/2",
            (SymmetryGroups.QuarterTurn(n).Average(a) - ComplexStructureSplit.ComplexLinearPart(a, j)).FrobeniusNorm());

        Fmt.Section("Nested symmetry G1 = Z3 inside G2 = Z3 x U(1)_J: the error splits by layer");
        var nested = EquivariantProjection.Nested(a, z3, g);
        Fmt.Line($"||A - P2 A||^2 = {Fmt.F(nested.ToLarge)}  =  ||A - P1 A||^2 + ||P1 A - P2 A||^2 = {Fmt.F(nested.ToSmall)} + {Fmt.F(nested.Between)}");
        Fmt.Check("NestedResidual.PythagorasDefect", nested.PythagorasDefect);
        Fmt.Check("|| P2 - P2 P1 ||   (projecting in two steps = one step)", (g.Average(z3.Average(a)) - pa).FrobeniusNorm());

        Fmt.Section("The ladder of §15 (OperatorLadder.Classify): how far is each operator from each rung?");
        Console.WriteLine($"    {"rung",-48}{"dim",5}{"rho(A)",10}{"rho(near)",11}{"rho(P_Z3 A)",13}");
        var widelyLinear = z3.Average(a);   // balanced but with a conjugate part
        var ra = OperatorLadder.Classify(a);
        var rn = OperatorLadder.Classify(nearly);
        var rw = OperatorLadder.Classify(widelyLinear);
        for (var i = 0; i < ra.Count; i++)
            Console.WriteLine($"    {ra[i].Rung.Name,-48}{ra[i].Rung.ClassDimension,5}{Fmt.F(ra[i].Rho),10}{Fmt.F(rn[i].Rho),11}{Fmt.F(rw[i].Rho),13}");
        Fmt.Line("=> P_Z3(A) is exactly on the Montoya-Eid rung (rho = 0) but not on the draft's rung: it has a conjugate part.");
    }
}
