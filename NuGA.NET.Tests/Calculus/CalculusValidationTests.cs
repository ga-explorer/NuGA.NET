using NuGA.NET.GeometricAlgebra.Validations;
using NuGA.NET.QuadraticSpaces.Validations.Calculus;
using Xunit;
using static NuGA.NET.QuadraticSpaces.Validations.Calculus.SpaceCalculusAccuracyEvaluator;

namespace NuGA.NET.Tests.Calculus;

/// <summary>Runs the accuracy evaluators of the calculus with a few random problems.</summary>
public class CalculusValidationTests
{
    [Theory]
    [InlineData(2, 1, 0), InlineData(3, 0, 0), InlineData(3, 1, 0), InlineData(3, 0, 1), InlineData(4, 2, 0)]
    public void MultivectorsMatchReference(int n, int q, int r)
    {
        var evaluator = new MultivectorCalculusAccuracyEvaluator(n, q, r, 30);
        evaluator.Run();
        Assert.Empty(evaluator.Defects);
    }

    public static TheoryData<MetricKind, int> Metrics()
    {
        var data = new TheoryData<MetricKind, int>();
        foreach (var kind in Enum.GetValues<MetricKind>())
            foreach (var n in new[] { 3, 4 }) data.Add(kind, n);

        return data;
    }

    [Theory, MemberData(nameof(Metrics))]
    public void SpacesMatchReference(MetricKind kind, int n)
    {
        var evaluator = new SpaceCalculusAccuracyEvaluator(kind, n, n == 3 ? 12 : 6)
        {
            // With so few trials the 95th percentile is the largest error, so the limit is higher than the 10 κ·eps of a full run.
            DefectThreshold = 30
        };
        evaluator.Run();
        Assert.Empty(evaluator.Defects);
    }

    [Fact]
    public void GeometryMatchesReference()
    {
        var evaluator = new GeometryCalculusAccuracyEvaluator(5) { DefectThreshold = 30 };
        evaluator.Run();
        Assert.Empty(evaluator.Defects);
    }
}
