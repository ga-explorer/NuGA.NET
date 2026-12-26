using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Validations.Filtering;
using Xunit;

namespace NuGA.NET.Tests.Filtering;

/// <summary>Runs the evaluator of the filters.</summary>
public class FilterValidationTests
{
    [Fact]
    public void LinearFiltersMatchReference() => Assert.All(FilterEvaluator.MeasureLinearFilter(50), x => Assert.False(x.IsDefect, x.ToString()));

    [Fact]
    public void ErrorsHaveTheEstimatedCovariance() => Assert.All(FilterEvaluator.CheckConsistency(300), x => Assert.True(x.Result.IsConsistent, x.ToString()));

    [Fact]
    public void IteratedUpdateIsBestForLargeErrors()
    {
        var points = FilterEvaluator.CompareUpdateModes(60, steps: 2).Where(x => x.Problem == "points").ToDictionary(x => x.Mode, x => x.First);
        Assert.All(new[] { UpdateMode.SingleStep, UpdateMode.Invariant, UpdateMode.Unscented }, m => Assert.True(points[UpdateMode.Iterated] < 0.3 * points[m]));
    }
}
