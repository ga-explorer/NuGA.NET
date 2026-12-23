using NuGA.NET.GeometricAlgebra.Validations;
using Xunit;

namespace NuGA.NET.Tests.GeometricAlgebra;

/// <summary>
/// Runs the accuracy evaluators of GeometricAlgebra with a few random problems, and checks that no operation of
/// GeometricAlgebra fails or loses accuracy. The conformal test checks the QuadraticSpaces contestants too.
/// </summary>
public class ValidationTests
{
    private const int Trials = 30;

    public static TheoryData<int, int, int> Signatures()
    {
        var data = new TheoryData<int, int, int>();
        foreach (var n in new[] { 2, 3, 4 })
            foreach (var (q, r) in GeometricAlgebraAccuracyEvaluator.Signatures(n).Distinct())
                data.Add(n, q, r);

        return data;
    }

    [Theory]
    [MemberData(nameof(Signatures))]
    public void BladesAndVersorsMatchReference(int n, int q, int r)
    {
        var evaluator = new GeometricAlgebraAccuracyEvaluator(n, q, r, Trials);
        evaluator.Run();
        Assert.DoesNotContain(evaluator.Defects, defect => defect.Contains("/ GeometricAlgebra"));
    }

    [Theory]
    [MemberData(nameof(Signatures))]
    public void MultivectorsMatchReference(int n, int q, int r)
    {
        var evaluator = new MultivectorAccuracyEvaluator(n, q, r, Trials);
        evaluator.Run();
        Assert.Empty(evaluator.Defects);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void ConformalGeometryMatchesReference(int d)
    {
        var evaluator = new ConformalAccuracyEvaluator(d, 60);
        evaluator.Run();
        Assert.Empty(evaluator.Defects);
    }
}
