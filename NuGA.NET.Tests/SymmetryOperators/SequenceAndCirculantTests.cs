using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Transforms;
using Xunit;
using static NuGA.NET.Tests.SymmetryOperators.TestHelpers;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>Part I corrections: §3.1 (Prop. 3.1), §3.2 (sequence labels), Theorem 9(d). Checks C1–C3 of Appendix A.</summary>
public class SequenceAndCirculantTests
{
    [Fact]
    public void C1_S3_is_sqrt3_times_Fortescue_analysis()
    {
        // Fortescue's matrix typed independently: (1/3)[[1,1,1],[1,a,a²],[1,a²,a]], a = e^{j2π/3}.
        var a = Complex.FromPolarCoordinates(1, 2 * Math.PI / 3);
        var fortescue = Matrix<Complex>.Build.DenseOfArray(new[,]
        {
            { Complex.One, Complex.One, Complex.One },
            { Complex.One, a, a * a },
            { Complex.One, a * a, a },
        }) / 3;

        var s3 = new SequenceTransform(3).Matrix;
        Assert.True((s3 - Math.Sqrt(3) * fortescue).FrobeniusNorm() < 1e-15 * 10);
    }

    [Fact]
    public void C1_sequence_labels_in_abc_order()
    {
        // s₁ = (1, α, α²)/√3: phase b sits at +120° relative to a, i.e. it LEADS, so it is negative sequence in abc.
        var s1 = new SequenceTransform(3).BalancedSet(1);
        var phaseB = (s1[1] / s1[0]).Phase * 180 / Math.PI;
        Assert.Equal(120, phaseB, 9);
        Assert.Equal(SequenceLabel.Negative, SequenceTransform.Label(3, 1));
        Assert.Equal(SequenceLabel.Positive, SequenceTransform.Label(3, 2));

        // The physical positive-sequence set (1, α², α) lands in bin n − 1 = 2 of q = Sₙᴴu.
        var alpha = Complex.FromPolarCoordinates(1, 2 * Math.PI / 3);
        var positive = Vector<Complex>.Build.DenseOfArray([Complex.One, alpha * alpha, alpha]);
        var q = new SequenceTransform(3).Analyze(positive);
        Assert.True(q[0].Magnitude < 1e-14 && q[1].Magnitude < 1e-14);
        Assert.Equal(Math.Sqrt(3), q[2].Magnitude, 12);
        Assert.Equal(2, SequenceTransform.PositiveSequenceBin(3));
    }

    [Fact]
    public void C2_draft_route_fails_and_Prop31_routes_succeed()
    {
        var rng = Rng(2);
        var draftErrors = new List<double>();
        var worstCorrect = 0d;

        for (var trial = 0; trial < 200; trial++)
        {
            var z = CirculantOperator.Random(3, rng);
            var u = RandomComplexVector(3, rng);
            var reference = z.Apply(u);

            worstCorrect = Math.Max(worstCorrect, RelativeError(z.ApplyViaSequences(u), reference));
            worstCorrect = Math.Max(worstCorrect, RelativeError(z.ApplyViaBalancedSets(u), reference));
            draftErrors.Add(RelativeError(z.DraftRoute(u), reference));

            // The draft route is exactly a diagonal rescaling Λu of the phase phasors.
            var lambdaU = Vector<Complex>.Build.Dense(3, k => z.Eigenvalues[k] * u[k]);
            Assert.True(RelativeError(z.DraftRoute(u), lambdaU) < 1e-13);
        }

        Assert.True(worstCorrect < 1e-14, $"correct routes: {worstCorrect}");
        Assert.True(Median(draftErrors) > 0.5, $"draft median: {Median(draftErrors)}"); // paper: 1.13
    }

    [Fact]
    public void C3_reciprocity_gives_equal_positive_and_negative_gains()
    {
        var rng = Rng(3);
        var reciprocal = CirculantOperator.Random(3, rng, reciprocal: true);
        Assert.True(reciprocal.IsReciprocal());
        Assert.True(reciprocal.ReciprocityGap() < 1e-14);

        var general = CirculantOperator.Random(3, rng);
        Assert.False(general.IsReciprocal());
        Assert.True(general.ReciprocityGap() > 0.1); // paper: 3.04
    }

    [Fact]
    public void Circulant_eigenvectors_are_the_balanced_sets()
    {
        var rng = Rng(4);
        foreach (var n in new[] { 3, 4, 5, 8 })
        {
            var z = CirculantOperator.Random(n, rng);
            var seq = new SequenceTransform(n);
            for (var k = 0; k < n; k++)
            {
                var s = seq.BalancedSet(k);
                Assert.True(RelativeError(z.Matrix * s, z.Eigenvalues[k] * s) < 1e-13);
            }
        }
    }
}
